// Typed tests of the Hartree-Fock adapter to `optimization` and of the
// symmetry constraint (M5 part C; docs/verification/gradients.md,
// "Implementation correctness", "Provider", and the implementation record of
// part C), for every enabled scalar type:
//
//   - carried orbitals: C^T S C = I in the new metric and C in the retained
//     span (the M3 metric and span checks of a starting guess), the closed
//     block of an ROHF pattern carried on its own and the open block
//     S-orthogonal to it (nesting kept);
//   - the branch diagnostic: 1 for the same occupied space, 0 for a
//     constructed branch jump (an occupied orbital exchanged with a virtual);
//   - the symmetry constraint: Pi_sym symmetric and idempotent, fixed by every
//     operation (T_g Pi_sym = Pi_sym), of the rank of the totally symmetric
//     Cartesian displacements: 3 for C2v water, 1 for D_inf_h H2, 0 for an atom;
//   - the evaluator: the first call returns the first evaluation, a later one
//     the energy and gradient of a fresh SCF and gradient at the new geometry
//     (within the SCF convergence), the continuity near one, the energy scale
//     |E_1| + |E_2| + E_nuc of each SCF result (C18); a change of the
//     retained overlap rank between geometries is numerical_failure.
//
// Tolerances: metric and span checks 64 k e (the M3 guess checks use 8 e^(1/2));
// projector identities 64 n e; energies within 16 times the energy-change
// threshold, gradients within 4 times the orbital-gradient threshold plus
// 64 e (the part B tolerance).

#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include "../src/blocked_frame.hpp"

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace {
using namespace mahoqc;
using linalg::Matrix;
namespace grad = mahoqc::scf_gradient;

int failures = 0;
std::string type_name;

void check(bool condition, const std::string& message) {
    if (!condition) {
        ++failures;
        std::cerr << "FAILED [" << type_name << "]: " << message << '\n';
    }
}

template <class R> system::Molecule<R> molecule(const std::vector<std::string>& elements,
                                                const std::vector<std::array<R, 3>>& positions,
                                                std::int64_t multiplicity) {
    io::SystemInput<R> input;
    input.geometry.unit = io::LengthUnit::bohr;
    for (std::size_t a = 0; a < elements.size(); ++a) {
        io::Atom<R> atom;
        atom.element = elements[a];
        atom.position = positions[a];
        input.geometry.atoms.push_back(atom);
    }
    input.multiplicity = multiplicity;
    return system::make_molecule(input);
}

struct ShellText {
    std::int64_t atom, l;
    std::vector<std::string> exponents, coefficients;
};

basis::BasisInput basis_input(const std::vector<ShellText>& shells) {
    basis::BasisInput input;
    input.functions = basis::FunctionKind::spherical;
    for (std::size_t s = 0; s < shells.size(); ++s) {
        basis::ShellInput shell;
        shell.atom = shells[s].atom;
        shell.angular_momentum = shells[s].l;
        shell.exponents = shells[s].exponents;
        shell.coefficients = shells[s].coefficients;
        shell.location = "basis.shells[" + std::to_string(s) + "]";
        input.shells.push_back(shell);
    }
    return input;
}

std::vector<ShellText> water_shells() {
    return {{0, 0, {"6.0", "1.2"}, {"0.4", "0.7"}}, {0, 0, {"0.35"}, {"1"}}, {0, 1, {"1.1"}, {"1"}},
            {1, 0, {"1.2", "0.25"}, {"0.5", "0.6"}}, {2, 0, {"1.2", "0.25"}, {"0.5", "0.6"}}};
}

// The SCF problem and result at a molecule.
template <class R> struct Calculation {
    system::Molecule<R> molecule;
    basis::BasisSet<R> basis;
    integrals::IntegralResult<R> integrals;
    std::optional<scf::ScfProblem<R>> problem{};
    std::optional<scf::ScfResult<R>> result{};
};

template <class R>
std::unique_ptr<Calculation<R>> calculate(system::Molecule<R> m, const basis::BasisInput& input,
                                          const scf::ScfOptions<R>& options) {
    auto set = basis::detail::make_basis_set(m, input, nullptr);
    auto computed = integrals::compute_integrals(m, set);
    auto owner = std::unique_ptr<Calculation<R>>(new Calculation<R>{std::move(m), std::move(set), std::move(computed)});
    const auto& one = owner->integrals.spherical.one_electron;
    const auto& eri = owner->integrals.spherical.electron_repulsion;
    const auto counts = owner->molecule.electron_counts();
    owner->problem = scf::ScfProblem<R>{one.overlap, one.kinetic_energy, one.nuclear_attraction,
                                        {eri.data(), static_cast<std::size_t>(eri.size())},
                                        {eri.dimension(0), eri.dimension(1), eri.dimension(2), eri.dimension(3)},
                                        counts.alpha, counts.beta, system::nuclear_repulsion_energy(owner->molecule)};
    owner->result = scf::solve(*owner->problem, options);
    return owner;
}

template <class R> Matrix<R> columns(const Matrix<R>& c, Index first, Index count) {
    Matrix<R> m(c.rows(), count);
    for (Index j = 0; j < count; ++j) {
        for (Index i = 0; i < c.rows(); ++i) { m(i, j) = c(i, first + j); }
    }
    return m;
}

template <class R> Matrix<R> product(const Matrix<R>& a, const Matrix<R>& b, bool transpose_a = false) {
    Matrix<R> result(transpose_a ? a.columns() : a.rows(), b.columns());
    linalg::multiply(transpose_a ? linalg::Transpose::transpose : linalg::Transpose::none, linalg::Transpose::none,
                     R(1), a.view(), b.view(), R(0), result.view());
    return result;
}

template <class R> R max_abs_difference(const Matrix<R>& a, const Matrix<R>& b) {
    R worst(0);
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) { worst = std::max(worst, R(math::abs(R(a(i, j) - b(i, j))))); }
    }
    return worst;
}

template <class R> Matrix<R> identity(Index n) {
    Matrix<R> m(n, n);
    for (Index i = 0; i < n; ++i) { m(i, i) = R(1); }
    return m;
}

template <class R> std::vector<std::array<R, 3>> water_a() {
    return {{R(1) / R(16), R(-1) / R(32), R(1) / R(8)}, {R(1) / R(4), R(23) / R(16), R(-7) / R(8)},
            {R(-1) / R(8), R(-11) / R(8), R(-15) / R(16)}};
}
template <class R> std::vector<std::array<R, 3>> water_b() {
    return {{R(1) / R(16), R(0), R(1) / R(8)}, {R(5) / R(16), R(3) / R(2), R(-7) / R(8)},
            {R(-1) / R(8), R(-23) / R(16), R(-1)}};
}

template <class R> void test_carry_and_branch() {
    const R e = scalar_traits<R>::epsilon();
    auto options = scf::default_options<R>();
    const auto input = basis_input(water_shells());
    const auto a = calculate<R>(molecule<R>({"O", "H", "H"}, water_a<R>(), 1), input, options);
    // The overlap and retained frame at geometry B.
    const auto mb = molecule<R>({"O", "H", "H"}, water_b<R>(), 1);
    const auto set = basis::detail::make_basis_set(mb, input, nullptr);
    const auto computed = integrals::compute_integrals(mb, set);
    const Matrix<R> s = computed.spherical.one_electron.overlap.clone();
    const Index k = s.rows();
    const auto reduction = scf::reduce_overlap<R>(s, options.overlap_eigenvalue, 5);
    const Matrix<R> occupied = columns(a->result->coefficients, 0, 5);
    const R limit = R(64) * math::from_integer<R>(k) * e;
    for (const Index closed : {Index{0}, Index{3}}) {
        const Matrix<R> c = grad::carry_orbitals(occupied, s, reduction.x, closed);
        // The M3 metric check: C^T S C = I.
        const Matrix<R> sc = product(s, c);
        check(max_abs_difference(product(c, sc, true), identity<R>(5)) <= limit, "carried metric");
        // The span check: X X^T S C = C.
        const Matrix<R> coordinates = product(reduction.x, sc, true);
        check(max_abs_difference(product(reduction.x, coordinates), c) <= limit, "carried span");
        if (closed > 0) {
            // Nesting: the closed block is the closed block carried alone, and
            // the open block is S-orthogonal to it.
            const Matrix<R> alone = grad::carry_orbitals(columns(occupied, 0, closed), s, reduction.x, Index{0});
            check(max_abs_difference(columns(c, 0, closed), alone) <= limit, "closed block carried on its own");
            const Matrix<R> cross = product(columns(c, 0, closed), columns(sc, closed, 5 - closed), true);
            check(max_abs_difference(cross, Matrix<R>(closed, 5 - closed)) <= limit, "open block orthogonal to closed");
        }
    }
    // The branch diagnostic at geometry A.
    const Matrix<R>& sa = a->integrals.spherical.one_electron.overlap;
    const Matrix<R> s_a = sa.clone();
    check(math::abs(R(grad::smallest_overlap(occupied, s_a, occupied) - R(1))) <= limit, "same space: overlap 1");
    Matrix<R> jumped = occupied.clone();
    for (Index i = 0; i < k; ++i) { jumped(i, 4) = a->result->coefficients(i, 5); }
    // The singular value comes from the eigenvalues of M^T M, resolved to
    // about e, so a zero singular value is resolved to about e^(1/2).
    check(grad::smallest_overlap(occupied, s_a, jumped) <= math::sqrt(limit), "branch jump: overlap 0");
}

// The rank of a symmetric matrix with eigenvalues 0 or 1.
template <class R> Index projector_rank(const Matrix<R>& p) {
    R trace(0);
    for (Index i = 0; i < p.rows(); ++i) { trace += p(i, i); }
    Index rank = 0;
    while (math::from_integer<R>(rank) < trace - R(1) / R(2)) { ++rank; }
    return rank;
}

template <class R> void check_constraint(const std::string& name, const system::Molecule<R>& m, Index expected) {
    const R e = scalar_traits<R>::epsilon();
    const auto group = symmetry::detect(m);
    const auto projection = symmetry::symmetrize(m, group);
    const Index atoms = static_cast<Index>(m.nuclei().size()), n = 3 * atoms;
    const auto constraint = grad::symmetry_constraint(group, atoms);
    const Matrix<R>& p = constraint.projector;
    const R limit = R(64) * math::from_integer<R>(n) * e;
    check(p.rows() == n && p.columns() == n, name + ": shape");
    for (Index j = 0; j < n; ++j) {
        for (Index i = 0; i < n; ++i) { check(p(i, j) == p(j, i), name + ": symmetric"); }
    }
    check(max_abs_difference(product(p, p), p) <= limit, name + ": idempotent");
    for (const auto& op : grad::covariance_operations(group, atoms)) {
        Matrix<R> t(n, n);
        for (Index a = 0; a < atoms; ++a) {
            const Index image = op.permutation[static_cast<std::size_t>(a)];
            for (Index c = 0; c < 3; ++c) {
                for (Index r = 0; r < 3; ++r) {
                    t(3 * image + r, 3 * a + c) = op.matrix[static_cast<std::size_t>(c)][static_cast<std::size_t>(r)];
                }
            }
        }
        check(max_abs_difference(product(t, p), p) <= limit, name + ": T_g Pi_sym = Pi_sym");
    }
    check(projector_rank(p) == expected, name + ": rank " + std::to_string(projector_rank(p)));
    for (std::size_t d = 0; d < 3; ++d) { check(constraint.center[d] == group.center[d], name + ": center"); }
    static_cast<void>(projection);
}

template <class R> void test_constraint() {
    const R h = R(3) / R(2), z = R(-7) / R(8);
    check_constraint<R>("water C2v", molecule<R>({"O", "H", "H"}, {{R(0), R(0), R(1) / R(4)}, {R(0), h, z}, {R(0), R(-h), z}}, 1), 3);
    check_constraint<R>("H2 Dinfh", molecule<R>({"H", "H"}, {{R(0), R(0), R(-1)}, {R(0), R(0), R(1)}}, 1), 1);
    check_constraint<R>("Li O(3)", molecule<R>({"Li"}, {{R(1) / R(2), R(0), R(0)}}, 2), 0);
}

template <class R> grad::FirstEvaluation<R> first_of(const Calculation<R>& c, const scf::ScfOptions<R>& options) {
    const grad::GradientProblem<R> problem{c.molecule, c.basis, basis::FunctionKind::spherical, *c.problem, *c.result,
                                           options.method, options.overlap_eigenvalue, nullptr, false};
    const auto g = grad::hf_gradient(problem);
    const Index n = c.molecule.electron_counts().alpha;
    const Index rank = c.result->coefficients.columns();
    return {c.result->total, grad::energy_scale(*c.result), g.total.clone(), std::nullopt, static_cast<Index>(c.result->history.size()), g.warnings,
            columns(c.result->coefficients, 0, n), std::nullopt, c.result->labels, rank,
            c.problem->overlap.rows() - rank};
}

template <class R> Matrix<R> geometry_of(const std::vector<std::array<R, 3>>& positions) {
    Matrix<R> g(3, static_cast<Index>(positions.size()));
    for (std::size_t a = 0; a < positions.size(); ++a) {
        for (std::size_t d = 0; d < 3; ++d) { g(static_cast<Index>(d), static_cast<Index>(a)) = positions[a][d]; }
    }
    return g;
}

template <class R> void test_evaluator() {
    const R e = scalar_traits<R>::epsilon();
    auto options = scf::default_options<R>();
    const auto input = basis_input(water_shells());
    const auto a = calculate<R>(molecule<R>({"O", "H", "H"}, water_a<R>(), 1), input, options);
    grad::EvaluatorSettings<R> settings{a->molecule,
                                        [input](const system::Molecule<R>& m) {
                                            return basis::detail::make_basis_set(m, input, nullptr);
                                        },
                                        basis::FunctionKind::spherical, options};
    std::shared_ptr<grad::HartreeFockEvaluator<R>> evaluator =
        std::make_shared<grad::HartreeFockEvaluator<R>>(settings, first_of(*a, options));
    const auto provider = grad::make_optimization_provider(evaluator);
    check(provider.gradient_noise == options.orbital_gradient, "gradient noise is the orbital-gradient threshold");
    const auto first = provider.evaluate(geometry_of(water_a<R>()), std::nullopt);
    check(first.energy == a->result->total && !first.continuity, "first evaluation returned");
    // The energy scale of C18: |E_1| + |E_2| + E_nuc of the SCF result, at least |E|.
    const R scale_a = R(R(math::abs(a->result->one_electron)) + R(math::abs(a->result->two_electron)) +
                        a->result->nuclear_repulsion);
    check(first.energy_scale == scale_a && scale_a >= R(math::abs(first.energy)), "energy scale of the first evaluation");
    const auto second = provider.evaluate(geometry_of(water_b<R>()), Index{1});
    // A fresh SCF and gradient at geometry B.
    const auto b = calculate<R>(molecule<R>({"O", "H", "H"}, water_b<R>(), 1), input, options);
    const grad::FirstEvaluation<R> fresh = first_of(*b, options);
    check(math::abs(R(second.energy - fresh.energy)) <= R(16) * options.energy_change, "energy of a fresh SCF");
    check(max_abs_difference(second.gradient, fresh.gradient) <= R(4) * options.orbital_gradient + R(64) * e,
          "gradient of a fresh SCF");
    check(second.continuity && *second.continuity > R(9) / R(10), "continuity near one");
    check(evaluator->record(2) != nullptr && evaluator->record(1) == nullptr, "records");
    if (const auto* record = evaluator->record(2)) {
        const auto& r = record->result;
        check(record->gradient && max_abs_difference(record->gradient->total, second.gradient) == R(0),
              "the gradient of the record without a method");
        check(second.energy_scale ==
                  R(R(math::abs(r.one_electron)) + R(math::abs(r.two_electron)) + r.nuclear_repulsion),
              "energy scale of a later evaluation from its SCF result");
    }
    // A retained-rank change: one diffuse s function per hydrogen (exponent
    // 1/20); the overlap eigenvalue 1 - S falls below the cutoff 1/100 at
    // R = 1/2 bohr (S = exp(-R^2/40)) and not at R = 1 bohr.
    {
        auto loose = scf::default_options<R>();
        loose.overlap_eigenvalue = R(1) / R(100);
        const auto diffuse = basis_input({{0, 0, {"0.05"}, {"1"}}, {1, 0, {"0.05"}, {"1"}}});
        const std::vector<std::array<R, 3>> close{{R(0), R(0), R(0)}, {R(0), R(0), R(1) / R(2)}};
        const auto c = calculate<R>(molecule<R>({"H", "H"}, close, 1), diffuse, loose);
        grad::EvaluatorSettings<R> s{c->molecule,
                                     [diffuse](const system::Molecule<R>& m) {
                                         return basis::detail::make_basis_set(m, diffuse, nullptr);
                                     },
                                     basis::FunctionKind::spherical, loose};
        grad::HartreeFockEvaluator<R> rank_change(s, first_of(*c, loose));
        static_cast<void>(rank_change.evaluate(geometry_of(close), std::nullopt));
        try {
            static_cast<void>(rank_change.evaluate(geometry_of<R>({{R(0), R(0), R(0)}, {R(0), R(0), R(1)}}), Index{1}));
            check(false, "rank change accepted");
        } catch (const Error& error) {
            check(error.kind() == ErrorKind::numerical_failure &&
                      std::string(error.what()).find("retained overlap rank changed from 1 (1 dropped)") != std::string::npos,
                  std::string("rank change error: ") + error.what());
        }
    }
}

// The handover to the SCF at a first and a second geometry: the fixture of
// docs/verification/scf.md, four H atoms on a line with one dropped mode, where the invariance
// limit lies between the gates of three and of four functions.
template <class R> void test_handover() {
    const R e = scalar_traits<R>::epsilon();
    std::vector<ShellText> shells;
    for (std::int64_t i = 0; i < 4; ++i) { shells.push_back({i, 0, {"0.52"}, {"1"}}); }
    grad::detail::BlockedFrame<R> blocked;
    std::vector<R> limits;
    for (const int last : {150, 151}) {
        const system::Molecule<R> m = molecule<R>({"H", "H", "H", "H"},
                                   {{R(0), R(0), R(0)}, {R(0), R(0), R(1) / R(2)}, {R(0), R(0), R(9) / R(10)},
                                    {R(0), R(0), R(last) / R(100)}}, 1);
        const auto set = basis::detail::make_basis_set(m, basis_input(shells), nullptr);
        const auto s = integrals::overlap(m, set);
        const scf::Orthogonalization<R> reduced = scf::reduce_overlap<R>(s.view(), R(R(1) / R(200)));
        const auto group = symmetry::detect(m);
        blocked.adapt(group, symmetry::decompose(group), set, s, reduced.x);
        const R expected = e * (reduced.spectrum(3) / reduced.spectrum(1));
        check(reduced.x.columns() == 3 && blocked.view.invariance == expected &&
                  blocked.adapted.invariance == expected && expected > R(R(100) * e) && expected < R(R(120) * e),
              "the invariance limit handed to the SCF");
        limits.push_back(expected);
    }
    check(limits[0] != limits[1], "two geometries with different limits");
}

template <class R> void run(std::string_view name) {
    type_name = std::string(name);
    test_carry_and_branch<R>();
    test_constraint<R>();
    test_evaluator<R>();
    test_handover<R>();
}

} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        linalg::set_backend_threads(1);
        run<Binary32>("binary32");
        run<Binary64>("binary64");
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>("binary128");
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>("mpfr");
#endif
    } catch (const std::exception& error) {
        std::cerr << "Unexpected exception: " << error.what() << '\n';
        return 1;
    }
    if (failures != 0) {
        std::cerr << failures << " checks failed\n";
        return 1;
    }
    std::cout << "all checks passed\n";
    return 0;
}

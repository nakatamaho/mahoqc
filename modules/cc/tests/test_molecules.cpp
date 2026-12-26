// The references of SCF calculations and the solver on molecules. The full CI
// roots come from mahoqc-ci's library, which shares no equation with cc.
// See docs/verification/cc.md, "Part B, second step".
#include "../src/triples.hpp"
#include "closed_model.hpp"
#include "handmade.hpp"
#include "molecule.hpp"

#include "mahoqc/cc/diagnostics.hpp"
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/posthf/mp2.hpp"
#include "mahoqc/posthf/transform.hpp"

#include <algorithm>
#include <functional>
#include <iomanip>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::triples;
using linalg::Matrix;

template <typename R> R eps() { return scalar_traits<R>::epsilon(); }

template <RealScalar R> SolverOptions<R> tight(const R& factor) {
    SolverOptions<R> o;
    o.residual = o.energy_change = factor * eps<R>();
    o.max_iterations = 300;
    return o;
}
template <RealScalar R> Solution<R> run(const Molecular<R>& m, const SolverOptions<R>& o) {
    return solve(m.space(), m.backend, o);
}

// The lowest full CI root of spin S = M_S in the space of the alpha orbitals, and
// the weight of the reference determinant in it.
template <RealScalar R> std::pair<R, R> full_ci(const Molecular<R>& m) {
    const Matrix<R>& c = m.result.coefficients;
    const Index n = c.columns();
    const auto count = static_cast<std::size_t>(n);
    const ci::ActiveOrbitals orbitals{
        std::vector(count, ci::OrbitalClass::active), std::vector<ci::LabelCode>(count, 0), {0}};
    const auto integrals = posthf::transform_active<R>(m.problem, c.view(), 512);
    const ci::DenseTwoElectron<R> source(n, integrals.unique.view());
    const Matrix<R> inactive(c.rows(), 0);
    const auto ham = ci::inactive_fock<R>(m.problem, inactive.view(), c.view(), source, false);
    const ci::StringSpace a(orbitals, m.problem.n_alpha), b(orbitals, m.problem.n_beta);
    const ci::CiSpace space(a, b, ci::Model::fci, m.problem.n_alpha - m.problem.n_beta, 0);
    const ci::ReplacementTable ta(a, space.alpha_groups()), tb(b, space.beta_groups());
    ci::SolverOptions<R> o;
    o.solver = ci::Solver::dense;
    const auto block = ci::solve_block<R>(space, {ta, tb}, ham, o);
    // The first string of each spin occupies the lowest orbitals.
    const R x = block.roots.vectors(0, 0);
    return {block.roots.values(0), R(x * x)};
}

// CCSD of two electrons is full CI. The reference energy and the root differ only
// by rounding, whatever is left of f_ia.
template <RealScalar R> void two_electrons() {
    // One molecule of each method in software arithmetic of 256 bits, for its time.
    const bool quick = scalar_traits<R>::precision() <= 113;
    for (const char* name : {"h2", "heh+", "h2-triplet"}) {
        if (!quick && std::string_view(name) == "h2") {
            continue;
        }
        const Molecular<R> m(recipe(name));
        const auto [root, weight] = full_ci(m);
        check(weight > R(9) / R(10), std::string(name) + ": the root is not that of the reference");
        const auto s = run(m, tight<R>(R(64)));
        const R off = s.total_energy - root;
        check(math::abs(off) < R(64) * eps<R>() * R(4) && s.energy.total() < R(-1) / R(10000),
              std::string(name) + ": full CI, off by " + format_decimal(off) + ", correlation " +
                  format_decimal(s.energy.total()));
        if (quick) {
            const auto standard = run(m, SolverOptions<R>{});
            check(near<R>(standard.total_energy, root, R(4) * SolverOptions<R>{}.residual),
                  std::string(name) + ": full CI with the default thresholds");
        }
        std::cout << scalar_traits<R>::name << ' ' << name << " cc "
                  << format_decimal(s.total_energy) << " cc-ci " << format_decimal(off)
                  << " weight " << format_decimal(weight) << " evaluations " << s.history.size()
                  << '\n';
    }
}

// The same closed-shell solution from two methods; the orbitals may differ by a
// sign.
template <RealScalar R> void unrestricted() {
    const Molecular<R> rhf(recipe("h4")), uhf(recipe("h4"), Setup{scf::Method::uhf});
    // Beyond binary128 the runs stop earlier, for their time.
    const bool quick = scalar_traits<R>::precision() <= 113;
    const R stop = quick ? R(256) * eps<R>() : power_of_two<R>(-64);
    const SolverOptions<R> options = tight<R>(R(stop / eps<R>()));
    const auto a = run(rhf, options), b = run(uhf, options);
    // First order in what is left of the SCF gradients and of the residuals.
    const R limit = R(16) * math::max(stop, scf::default_options<R>().orbital_gradient);
    check(near<R>(a.energy.same_spin, b.energy.same_spin, limit) &&
              near<R>(a.energy.opposite_spin, b.energy.opposite_spin, limit) &&
              near<R>(a.energy.singles, b.energy.singles, limit) &&
              near<R>(a.total_energy, b.total_energy, limit) &&
              a.energy.same_spin < R(-1) / R(10000),
          "UHF and RHF");
    // Equal spins of RHF: the same numbers in both blocks, up to rounding.
    const auto& t = a.amplitudes;
    for (Index k = 0; k < t.singles(alpha).rows() * t.singles(alpha).columns(); ++k) {
        check(near<R>(t.singles(alpha).data()[k], t.singles(beta).data()[k], R(64) * eps<R>()),
              "RHF: equal spins");
    }
    std::cout << scalar_traits<R>::name << " UHF-RHF "
              << format_decimal(R(b.total_energy - a.total_energy)) << '\n';
}

// One RHF reference, both formulations: the results, and the rows as
// compare_histories says. The iterations are the same function of the same numbers,
// but with eight vectors rounding may select another number of DIIS pairs. Their
// thresholds are therefore below the limit of the results. Returns the solutions of the
// closed shell and of the spin blocks.
template <RealScalar R>
std::pair<Solution<R>, Solution<R>>
compare_formulations(const std::string& name, const ReferenceSpace<R>& both,
                     const ReferenceSpace<R>& one, const AoBackend<R>& backend,
                     const SolverOptions<R>& options, const R& limit) {
    auto a = solve(one, backend, options), b = solve(both, backend, options);
    check(a.amplitudes.closed_shell() && !b.amplitudes.closed_shell(), name + ": forms");
    const auto distance = [](const R& x, const R& y) -> R { return math::abs(R(x - y)); };
    const Aligned<R> rows = compare_histories<R>(a, b, options, limit, name);
    const R correlation = distance(a.energy.total(), b.energy.total());
    const R parts = math::max(distance(a.energy.singles, b.energy.singles),
                              math::max(distance(a.energy.same_spin, b.energy.same_spin),
                                        distance(a.energy.opposite_spin, b.energy.opposite_spin)));
    const R amplitudes = largest_difference(expanded(a.amplitudes), b.amplitudes);
    const auto x = t1_diagnostic(a.amplitudes, scf::Method::rhf),
               y = t1_diagnostic(b.amplitudes, scf::Method::rhf);
    check(x && y, name + ": T1 diagnostic");
    std::cout << scalar_traits<R>::name << ' ' << name
              << " closed shell - spin blocks, in e: " << "total "
              << format_decimal(R((a.total_energy - b.total_energy) / eps<R>())) << " parts "
              << format_decimal(R(parts / eps<R>())) << " amplitudes "
              << format_decimal(R(amplitudes / eps<R>())) << " correlation "
              << format_decimal(R(correlation / eps<R>())) << "; " << rows.rows
              << " rows: residual " << format_decimal(R(rows.residual / eps<R>())) << " energy "
              << format_decimal(R(rows.energy / eps<R>())) << " other DIIS pairs from row "
              << rows.pairs_differ << " (0: none); T1 "
              << format_decimal(R(distance(*x, *y) / eps<R>())) << "; T1 " << format_decimal(*x)
              << " evaluations " << a.history.size() << " and " << b.history.size() << '\n';
    const R size = math::max(R(1), R(math::abs(both.reference_energy)));
    check(parts <= limit && amplitudes <= limit && correlation <= limit &&
              distance(*x, *y) <= limit &&
              distance(a.total_energy, b.total_energy) <= R(limit + R(4) * eps<R>() * size),
          name + ": the formulations differ");
    return {std::move(a), std::move(b)};
}

template <RealScalar R> void formulations() {
    const bool quick = scalar_traits<R>::precision() <= 113;
    for (const char* name : {"h2", "heh+", "h4", "h2o"}) {
        const std::string_view all = name;
        // For the time of the test; cc-closed-shell-mpfr has two and three holes.
        if ((all == "h2o" && scalar_traits<R>::precision() > 53) || (all == "h4" && !quick)) {
            continue;
        }
        const Molecular<R> m(recipe(name));
        const auto one =
            make_reference(m.problem, m.options, m.result, Formulation::automatic, 0, m.group());
        check(one.space.closed_shell && one.space.spins[1].occupied.rows() == 0,
              std::string(name) + ": automatic");
        SolverOptions<R> o;
        if (!quick) {
            o.residual = o.energy_change = power_of_two<R>(-64);
        }
        // With eight vectors single rows of H2 were seen to differ by much more than
        // the results, see docs/verification/cc.md, "Part C". With three the whole
        // histories are compared.
        const bool pair = all == "h2" || all == "heh+";
        if (pair) {
            o.diis_size = 3;
        } else { // so tight that the results do not depend on the path
            o = tight<R>(R(all == "h4" ? 16 : 128));
        }
        compare_formulations(name, m.space(), one.space, m.backend, o, R(R(64) * eps<R>()));
        if (pair) {
            const auto s = solve(one.space, m.backend, tight<R>(R(64)));
            const R off = s.total_energy - full_ci(m).first;
            check(math::abs(off) < R(256) * eps<R>(),
                  std::string(name) + ": closed shell, full CI");
            std::cout << scalar_traits<R>::name << ' ' << name << " closed shell - full CI "
                      << format_decimal(off) << '\n';
        }
    }
}

// Evaluation 2 has the energy of M6, up to the products of f_ia, which are of
// second order in the SCF gradient, and rounding.
template <RealScalar R> void second_order() {
    for (const char* name : {"h4", "h3"}) {
        const Molecular<R> m(recipe(name));
        SolverOptions<R> o;
        o.residual = o.energy_change = R(1000);
        const auto s = run(m, o);
        const auto mp2 = posthf::mp2<R>({m.problem, m.result, m.options});
        const R g = scf::default_options<R>().orbital_gradient;
        const R limit = R(16) * eps<R>() + R(16) * g * g;
        check(s.history.size() == 2 && near<R>(s.energy.same_spin, mp2.same_spin, limit) &&
                  near<R>(s.energy.opposite_spin, mp2.opposite_spin, limit) &&
                  math::abs(s.energy.singles) <= R(16) * g * g && mp2.same_spin < R(-1) / R(100000),
              std::string(name) + ": M6, same spin " + format_decimal(mp2.same_spin));
        std::cout << scalar_traits<R>::name << ' ' << name << " step 2 - M6: same "
                  << format_decimal(R(s.energy.same_spin - mp2.same_spin)) << " opposite "
                  << format_decimal(R(s.energy.opposite_spin - mp2.opposite_spin)) << " singles "
                  << format_decimal(s.energy.singles) << '\n';
    }
}

template <RealScalar R> void limits() {
    using enum scf::Method;
    const R rough = R(8) * math::sqrt(eps<R>());
    const auto refused = [](const Handmade<R>& m, const std::string& message,
                            ErrorKind kind = ErrorKind::numerical_failure) {
        fails([&] { m.make(); }, kind, message);
    };
    // What a clean reference holds.
    for (const auto method : {rhf, uhf}) {
        Handmade<R> m(3, 1, 1, method);
        const auto r = m.make();
        check(r.space.reference_energy == R(-3) && r.space.gap_limit == R(rough * R(2)) &&
                  r.checks.gap[0] == R(1) && r.checks.gap[1] == R(1) &&
                  r.checks.defect[0] == R(0) && r.space.spins[1].energies(2) == R(2) &&
                  r.space.spins[1].fock(1, 1) == R(1) && r.one_body(2, 2) == R(2) &&
                  r.checks.metric_limit == R(R(96) * eps<R>() / (R(1) - R(3) * eps<R>())),
              "clean reference");
    }
    // Every failure of its own.
    const auto defaults = scf::default_options<R>();
    Handmade<R> m(3, 1, 1, rhf);
    m.result.history.back().energy_change = defaults.energy_change;
    refused(m, "CCSD reference: SCF energy change");
    m.result.history.back().energy_change = R(-defaults.energy_change);
    refused(m, "SCF energy change");
    m.result.history.back().energy_change = R(defaults.energy_change / R(2));
    m.make();
    m.options.energy_change = defaults.energy_change / R(2); // the smaller one counts
    refused(m, "SCF energy change");
    m.options.energy_change = R(1); // a looser request changes nothing
    m.make();
    m.result.history.back().max_residual = defaults.orbital_gradient;
    refused(m, "SCF orbital gradient");
    m.options.orbital_gradient = R(1);
    refused(m, "SCF orbital gradient");
    m.result.history.back().max_residual = R(defaults.orbital_gradient / R(2));
    m.make();
    m.options.orbital_gradient = defaults.orbital_gradient / R(2);
    refused(m, "SCF orbital gradient");

    for (const std::size_t s : {0U, 1U}) {
        const std::string spin = s == 0 ? "alpha " : "beta ";
        const Index o = s == 0 ? 2 : 1; // of three orbitals, with 2 alpha and 1 beta
        const auto fresh = [] { return Handmade<R>(3, 2, 1, uhf); };
        const auto orbitals = [s](Handmade<R>& u) -> Matrix<R>& {
            return s == 0 ? u.result.coefficients : u.result.unrestricted->coefficients_beta;
        };
        const auto energies = [s](Handmade<R>& u) -> linalg::Vector<R>& {
            return s == 0 ? u.result.orbital_energies
                          : u.result.unrestricted->orbital_energies_beta;
        };
        auto u = fresh();
        // The metric: C^T C - 1 is 2x + x^2 with x near a_K / 2.
        orbitals(u)(2, 2) += R(128) * eps<R>();
        refused(u, spin + "metric defect");
        u = fresh();
        orbitals(u)(2, 2) += R(16) * eps<R>();
        u.make();
        // The gap of this spin alone; both levels are exact.
        u = fresh();
        u.level(o, u.h(o - 1, o - 1));
        refused(u, spin + "gap " + format_decimal(R(0)) + " must be above");
        // Four times the defect of either spin limits the gaps of both.
        u = fresh();
        energies(u)(0) = R(-1);
        refused(u, "alpha gap " + format_decimal(R(1)) + " must be above " + format_decimal(R(4)));
        // f_ia of this spin alone: the other spin has both orbitals in one class.
        // Its limit is d_s = 2 `rough`.
        u = fresh();
        u.couple(o - 1, o, R(R(2) * rough * R(9) / R(8)));
        refused(u, spin + "occupied-virtual Fock block");
        u = fresh();
        u.couple(o - 1, o, R(R(2) * rough * R(7) / R(8)));
        const auto r = u.make();
        check(r.space.spins[s].fock(o - 1, o) == u.h(o - 1, o) &&
                  r.space.gap_limit > R(4) * u.h(o - 1, o),
              "f_ia is kept as measured");
    }
    // The order, and that of the spins, with all failures at once.
    {
        Handmade<R> u(3, 1, 1, uhf);
        auto& beta_orbitals = u.result.unrestricted->coefficients_beta;
        const R off = R(1) + R(128) * eps<R>();
        u.result.history.back().energy_change = R(1);
        u.result.history.back().max_residual = R(1);
        u.result.coefficients(2, 2) = beta_orbitals(2, 2) = off;
        u.level(1, R(0));
        u.couple(0, 2, R(1) / R(4));
        refused(u, "SCF energy change");
        u.result.history.back().energy_change = R(0);
        refused(u, "SCF orbital gradient");
        u.result.history.back().max_residual = R(0);
        refused(u, "alpha metric defect");
        u.result.coefficients(2, 2) = R(1);
        refused(u, "beta metric defect");
        beta_orbitals(2, 2) = R(1);
        refused(u, "alpha gap");
        u.level(1, R(1));
        u.level(2, R(8));
        u.couple(0, 2, R(1) / R(64)); // 4 r = 0.09 is below the gap
        if (R(1) / R(64) > R(8) * rough) {
            refused(u, "alpha occupied-virtual Fock block");
        }
    }
    // An empty class has no gap and nothing to compare.
    {
        const Handmade<R> u(3, 3, 0, uhf);
        const auto r = u.make();
        check(!r.checks.gap[0] && !r.checks.gap[1], "empty classes");
        check(solve(r.space, AoBackend<R>(r.one_body.view(), u.eri), SolverOptions<R>{})
                  .history.empty(),
              "empty classes: no iteration");
    }
    // Data that do not fit together.
    Handmade<R> open(3, 1, 1, rhf);
    open.options.method = rohf;
    refused(open, "inconsistent SCF data", ErrorKind::internal_error);
    open.options.method = uhf;
    refused(open, "inconsistent SCF data", ErrorKind::internal_error);
    open.options.method = rhf;
    open.electrons_a = 2;
    refused(open, "inconsistent SCF data", ErrorKind::internal_error);
    open.electrons_a = 1;
    open.result.total = R(-4);
    refused(open, "inconsistent SCF data", ErrorKind::internal_error);
    open.result.total = R(-3);
    open.result.coefficients(1, 1) = R(R(0) / R(0));
    refused(open, "nonfinite");
}

// CC-EQ-018 needs one set of orbitals; the table of docs/design/cc.md.
template <RealScalar R> void resolution() {
    using enum scf::Method;
    using enum Formulation;
    check(resolve(automatic, rhf) == closed_shell && resolve(closed_shell, rhf) == closed_shell &&
              resolve(spin_orbital, rhf) == spin_orbital,
          "formulation of RHF");
    for (const auto method : {uhf, rohf}) {
        check(resolve(automatic, method) == spin_orbital &&
                  resolve(spin_orbital, method) == spin_orbital,
              "formulation of open shells");
        try {
            resolve(closed_shell, method);
        } catch (const Error& e) {
            check(e.kind() == ErrorKind::invalid_input && e.location() == "cc.formulation",
                  "formulation: kind or place");
            continue;
        }
        check(false, "closed shell for an open-shell method");
    }
    // f_ia is half of its limit, so that the stationarity of both spins is measured.
    Handmade<R> m(3, 1, 1, rhf);
    const R coupling = R(8) * math::sqrt(eps<R>());
    m.couple(0, 1, coupling);
    const auto one = m.make(automatic), both = m.make();
    for (const auto* r : {&one, &both}) {
        check(r->checks.stationarity[0] == coupling && r->checks.stationarity[1] == coupling &&
                  r->checks.stationarity_limit == R(2) * coupling,
              "closed shell: stationarity of both spins");
    }
    check(one.space.closed_shell && !both.space.closed_shell &&
              one.space.reference_energy == both.space.reference_energy &&
              one.space.gap_limit == both.space.gap_limit && one.checks.gap == both.checks.gap &&
              one.checks.defect == both.checks.defect && one.checks.metric == both.checks.metric &&
              one.checks.stationarity == both.checks.stationarity &&
              one.checks.stationarity_limit == both.checks.stationarity_limit,
          "closed shell: the same checks");
    const auto wanted = reduced(both.space);
    check(equal<R>(one.space.spins[0].fock.view(), wanted.spins[0].fock.view()) &&
              equal<R>(one.space.spins[0].virtuals.view(), wanted.spins[0].virtuals.view()) &&
              equal<R>(one.space.spins[0].occupied.view(), wanted.spins[0].occupied.view()) &&
              one.space.spins[0].fock(0, 1) == coupling,
          "closed shell: orbitals");
    const SpinSpace<R>& second = one.space.spins[1];
    for (const Matrix<R>* x :
         {&second.occupied, &second.virtuals, &second.fock, &second.frozen_density}) {
        check(x->rows() == 0 && x->columns() == 0, "closed shell: one set of orbitals");
    }
    check(second.energies.size() == 0 && &one.space.spin(beta) == &one.space.spins[0] &&
              &one.space.spin(alpha) == &one.space.spins[0] &&
              &both.space.spin(beta) == &both.space.spins[1],
          "closed shell: both spins name the first set");
    // f_ia is refused as with two spins.
    m.couple(0, 1, R(R(16) * math::sqrt(eps<R>()) * R(9) / R(8)));
    fails([&] { m.make(automatic); }, ErrorKind::numerical_failure,
          "alpha occupied-virtual Fock block");
    m.options.method = uhf;
    fails([&] { m.make(closed_shell); }, ErrorKind::invalid_input, "needs an RHF reference");
}

// Columns of the unit matrix.
template <RealScalar R> Matrix<R> units(Index n, const std::vector<Index>& columns) {
    Matrix<R> c(n, std::ssize(columns));
    for (Index p = 0; p < c.columns(); ++p) {
        c(columns[static_cast<std::size_t>(p)], p) = R(1);
    }
    return c;
}

// Which numbers the limits are made of, each where another choice differs.
template <RealScalar R> void scales() {
    using enum scf::Method;
    const R rough = R(8) * math::sqrt(eps<R>());
    { // Four functions, two orbitals: 32 K e with K = 4 is 128e, with 2 it is 64e.
        Handmade<R> m(4, 1, 1, rhf);
        m.result.coefficients = units<R>(4, {0, 1});
        m.result.overlap_eigenvalues(0) = m.result.overlap_eigenvalues(1) = R(0); // dropped
        m.result.orbital_energies = linalg::Vector<R>(2);
        m.result.orbital_energies(1) = R(1);
        m.result.coefficients(0, 0) = R(1) + R(48) * eps<R>();
        const auto r = m.make();
        check(r.checks.metric[1] > R(80) * eps<R>() && r.checks.metric[1] < R(112) * eps<R>() &&
                  r.space.spins[0].occupied.rows() == 4 && r.space.spins[0].virtuals.columns() == 1,
              "rectangular orbitals");
        m.result.coefficients(0, 0) = R(1) + R(80) * eps<R>();
        fails([&] { m.make(); }, ErrorKind::numerical_failure, "alpha metric defect");
    }
    { // Only a beta level is large.
        Handmade<R> m(3, 1, 1, uhf);
        m.h(2, 2) = R(64);
        typename scf::ScfResult<R>::Unrestricted& u = *m.result.unrestricted;
        m.result.coefficients = units<R>(3, {0, 1});
        m.result.overlap_eigenvalues(0) = R(0); // dropped
        u.coefficients_beta = units<R>(3, {0, 2});
        m.result.orbital_energies = linalg::Vector<R>(2);
        u.orbital_energies_beta = linalg::Vector<R>(2);
        m.result.orbital_energies(1) = R(1);
        u.orbital_energies_beta(1) = R(64);
        const auto r = m.make();
        check(r.checks.resolution == R(rough * R(64)) && r.space.gap_limit == R(rough * R(64)) &&
                  r.checks.stationarity_limit == R(rough * R(64)),
              "scale of a beta level");
    }
    { // A diagonal element of f beyond every energy; r = 1/8, so g = 1/2.
        Handmade<R> m(3, 1, 1, rhf);
        m.h(2, 2) = R(17) / R(8);
        const auto r = m.make();
        check(r.checks.resolution == R(rough * R(2)) && r.space.gap_limit == R(1) / R(2) &&
                  r.checks.stationarity_limit == R(rough * R(17) / R(8)),
              "scale of the Fock matrix");
    }
    { // Two elements of f_ia, each below the limit, whose norm is above it.
        Handmade<R> m(3, 1, 1, rhf);
        const R x = R(2) * rough * R(3) / R(4);
        m.couple(0, 1, x);
        check(m.make().checks.stationarity[0] == x, "one coupling");
        m.couple(0, 2, x);
        fails([&] { m.make(); }, ErrorKind::numerical_failure, "alpha occupied-virtual Fock block");
    }
    // The Fock matrix is built as the SCF run built its own: with a compensated sum
    // if it was given a symmetry. Level 5 is 2 + 4 (e / 2), the plain sum is 2. The
    // record is synthetic: its options hold a function that is never called.
    {
        Handmade<R> m(6, 5, 5, rhf);
        const auto eri = [&m](Index p, Index q) -> R& {
            return m.eri[static_cast<std::size_t>(p * 7 + q * 7 * 36)];
        };
        for (Index p = 0; p < 6; ++p) {
            m.level(p, R(0));
        }
        for (Index p = 0; p < 5; ++p) {
            eri(5, p) = eri(p, 5) = p == 0 ? R(1) : R(eps<R>() / R(4));
        }
        m.result.orbital_energies(5) = R(2);
        const auto half = [&m] {
            Matrix<R> d(6, 6);
            for (Index i = 0; i < m.electrons_a; ++i) {
                d(i, i) = R(1);
            }
            return d;
        }();
        const auto expected = [&](bool compensated) {
            return scf::spin_fock<R>(m.problem(), rhf, half, half, compensated).alpha(5, 5);
        };
        check(expected(true) == R(2) + R(2) * eps<R>() && expected(false) == R(2),
              "compensated Fock matrix: the case");
        check(m.make().space.spins[0].fock(5, 5) == expected(false), "plain Fock matrix");
        m.options.prepare = [](const auto&) -> decltype(m.options.prepare(m.unit)) {
            throw std::logic_error("prepare was called");
        };
        check(m.make().space.spins[1].fock(5, 5) == expected(true), "compensated Fock matrix");
    }
}

// Records of the SCF that do not belong to the run, or are not finite. They are
// altered by hand and test the refusals only; that a record is that of the same
// physical run is what the molecules below show.
template <RealScalar R> void handover() {
    using enum scf::Method;
    using Change = std::function<void(Handmade<R>&)>;
    const R nan = R(0) / R(0), infinity = math::adjacent(scalar_traits<R>::largest(), true);
    const auto altered = [](const Change& change, ErrorKind kind, const std::string& message,
                            scf::Method method = rhf) {
        Handmade<R> m(3, 1, 1, method);
        m.make();
        change(m);
        fails([&] { m.make(); }, kind, message);
    };
    for (const Change& change : std::vector<Change>{
             [](auto& m) { m.result.cutoff *= R(2); }, [](auto& m) { m.nuclear = R(1); },
             [](auto& m) { m.result.nuclear_repulsion = R(1); },
             [](auto& m) { m.result.history.erase(m.result.history.begin()); },
             [](auto& m) { m.result.history = {{1, R(-3), R(0), R(0)}}; },
             [](auto& m) { m.result.history.clear(); },
             [](auto& m) { m.options.max_iterations = 1; },
             [](auto& m) { m.result.history[1].iteration = 3; },
             [](auto& m) { m.result.history[0].iteration = 0; },
             [](auto& m) { m.result.history[0].energy_change = R(0); },
             [](auto& m) { m.result.history[1].energy_change.reset(); },
             [](auto& m) {
                 m.result.history = {
                     {1, R(-2), {}, R(1)}, {2, R(-3), {}, R(0)}, {3, R(-3), R(0), R(0)}};
             },
             [](auto& m) { m.result.history[0].max_residual = R(-1); },
             [](auto& m) { m.result.history[1].max_residual = R(-1); },
             [](auto& m) { m.result.history[1].total_energy = R(-4); }}) {
        altered(change, ErrorKind::internal_error, "inconsistent SCF data");
    }
    {
        Handmade<R> m(3, 1, 1, rhf);
        m.options.max_iterations = 2; // as many as there are rows
        m.make();
    }
    for (const R& x : {nan, infinity}) {
        const auto numerical = [&](const Change& change, const std::string& message,
                                   scf::Method method = rhf) {
            altered(change, ErrorKind::numerical_failure, "CCSD reference: nonfinite " + message,
                    method);
        };
        numerical([&](auto& m) { m.result.total = m.result.history[1].total_energy = x; },
                  "SCF constant or energy");
        numerical([&](auto& m) { m.result.cutoff = x; }, "SCF constant or energy");
        numerical([&](auto& m) { m.result.nuclear_repulsion = x; }, "SCF constant or energy");
        numerical([&](auto& m) { m.result.history[0].total_energy = x; }, "SCF history");
        numerical([&](auto& m) { m.result.history[1].energy_change = x; }, "SCF history");
        numerical([&](auto& m) { m.result.history[0].max_residual = x; }, "SCF history");
        numerical([&](auto& m) { m.result.density(2, 1) = x; }, "alpha density");
        numerical([&](auto& m) { m.result.unrestricted->density_beta(2, 1) = x; }, "beta density",
                  uhf);
        numerical([&](auto& m) { m.result.orbital_energies(2) = x; }, "alpha orbital energy");
    }
    // Both metrics come before anything that is made for the Fock matrix: before the
    // densities, and before the integrals, which scf refuses.
    for (const bool density : {true, false}) {
        Handmade<R> m(3, 1, 1, uhf);
        typename scf::ScfResult<R>::Unrestricted& u = *m.result.unrestricted;
        (density ? u.density_alpha : m.h)(0, 0) = nan;
        u.coefficients_beta(2, 2) = R(1) + R(128) * eps<R>();
        fails([&] { m.make(); }, ErrorKind::numerical_failure, "beta metric defect");
        u.coefficients_beta(2, 2) = R(1);
        if (density) {
            fails([&] { m.make(); }, ErrorKind::numerical_failure, "nonfinite alpha density");
        } else {
            fails([&] { m.make(); }, ErrorKind::internal_error, "inconsistent SCF data");
        }
    }
    // 4 r is beyond the range, while no spin has a gap to compare.
    Handmade<R> m(3, 3, 0, uhf);
    m.make();
    m.result.orbital_energies(0) = scalar_traits<R>::largest() / R(2);
    fails([&] { m.make(); }, ErrorKind::numerical_failure, "nonfinite limit of the gaps");
}

// The published CCSD energies of water, MEST p. 673, to half a unit of the last
// printed digit: the thresholds are far below it.
template <RealScalar R> void water(const std::string& library, std::string_view geometry) {
    basis::DataLocation location;
    location.environment_value = library;
    const auto energy = [&](const char* x, const char* y, const char* printed) {
        const R published = parse_decimal<R>(printed);
        const Recipe r = water_recipe(x, y);
        const Molecular<R> m(
            r, Setup{r.method, 0, false, Formulation::spin_orbital, &location, "cc-pVDZ"});
        const auto s = run(m, SolverOptions<R>{});
        std::cout << std::setprecision(12) << "water " << x << ' ' << s.total_energy
                  << " published " << std::setprecision(8) << published << " evaluations "
                  << s.history.size() << " residual " << s.history.back().residual << '\n';
        check(math::abs(s.total_energy - published) <= parse_decimal<R>("0.501e-6"),
              "water: published energy");
        const auto one =
            make_reference(m.problem, m.options, m.result, Formulation::automatic, 0, m.group());
        const auto closed = solve(one.space, m.backend, SolverOptions<R>{});
        check(math::abs(closed.total_energy - published) <= parse_decimal<R>("0.501e-6"),
              "water, closed shell: published energy");
    };
    if (geometry == "R") {
        energy("1.5152608290494988718", "1.0499011965171891144", "-76.238116");
    } else {
        energy("3.0305216580989977437", "2.0998023930343782289", "-75.929633");
    }
}

// Both forms of water from one RHF result with amplitudes that converge to rounding: the
// CCSD solutions, and their triples. The full CI energies of MEST, p. 673, are context: CCSD(T) is
// above at R and, as expected of it, below at 2R. No digits are compared.
template <RealScalar R> void water_triples(const std::string& library, std::string_view geometry) {
    basis::DataLocation location;
    location.environment_value = library;
    const bool far = geometry != "R";
    const Recipe r = far ? water_recipe("3.0305216580989977437", "2.0998023930343782289")
                         : water_recipe("1.5152608290494988718", "1.0499011965171891144");
    const Molecular<R> m(
        r, Setup{r.method, 0, false, Formulation::spin_orbital, &location, "cc-pVDZ"});
    const auto one =
        make_reference(m.problem, m.options, m.result, Formulation::automatic, 0, m.group());
    const SolverOptions<R> o = tight<R>(R(128));
    const auto [closed, blocks] =
        compare_formulations<R>("water", m.space(), one.space, m.backend, o, R(R(256) * eps<R>()));
    const auto a = triples(one.space, m.backend, closed, o),
               b = triples(m.space(), m.backend, blocks, o);
    const R root = parse_decimal<R>(far ? "-75.951665" : "-76.241860");
    std::cout << "water " << geometry << std::setprecision(12) << " CCSD(T) " << a.total_energy
              << " full CI " << root << " triples " << a.correction << " singles " << a.singles
              << " Fock " << a.fock << "; closed shell - spin blocks, in e:";
    using E = TriplesCorrection<R>;
    for (const auto part : {&E::correction, &E::connected, &E::singles, &E::fock}) {
        const R off = a.*part - b.*part;
        std::cout << ' ' << std::setprecision(3) << off / eps<R>();
        check(math::abs(off) <= R(256) * eps<R>(), "water: the triples of the forms differ");
    }
    std::cout << '\n';
    check(math::abs(a.total_energy - b.total_energy) <= R(512) * eps<R>() * R(76),
          "water: the total energies of the forms differ");
    check((a.total_energy < root) == far && math::abs(a.total_energy - root) < R(1) / R(100),
          "water: CCSD(T) and full CI");
}

// A case for cc-oracle.py --evaluate: the integrals over the SCF orbitals, the
// converged amplitudes and what the program makes of them.
template <RealScalar R> void dump(const std::string& name) {
    const Molecular<R> m(recipe(name));
    SolverOptions<R> options; // tight for the comparison with a root of full CI
    if (m.frozen_core > 0) {
        options = tight<R>(R(256));
    }
    const auto s = run(m, options);
    const auto last = residual(m.space(), m.backend, s.amplitudes);
    const Index n = m.result.coefficients.columns(), core = m.frozen_core;
    // The final orbitals of each spin, the frozen one first. It is read off its
    // density, which has rank one: a column divided by the root of the diagonal.
    check(core <= 1, "dump: at most one frozen orbital");
    std::array<Matrix<R>, 2> orbitals;
    for (std::size_t x = 0; x < 2; ++x) {
        const auto& spin = m.space().spins[x];
        const Index k = spin.occupied.rows(), o = spin.occupied.columns();
        orbitals[x] = Matrix<R>(k, n);
        if (core == 1) {
            const Matrix<R>& d = spin.frozen_density;
            Index large = 0;
            for (Index mu = 1; mu < k; ++mu) {
                large = d(mu, mu) > d(large, large) ? mu : large;
            }
            for (Index mu = 0; mu < k; ++mu) {
                orbitals[x](mu, 0) = d(mu, large) / math::sqrt(d(large, large));
            }
        }
        for (Index p = core; p < n; ++p) {
            for (Index mu = 0; mu < k; ++mu) {
                orbitals[x](mu, p) =
                    p < core + o ? spin.occupied(mu, p - core) : spin.virtuals(mu, p - core - o);
            }
        }
    }
    const std::array<const Matrix<R>*, 2> c{&orbitals[0], &orbitals[1]};
    const std::array<const char*, 2> names{"alpha", "beta"};
    Index count = 0;
    const auto line = [&](const auto&... words) {
        ((std::cout << words << ' '), ...);
        std::cout << '\n';
        ++count;
    };
    std::cout << std::hexfloat;
    const std::array<Index, 2> occupied{m.problem.n_alpha, m.problem.n_beta};
    line("case", name, "real");
    for (std::size_t x = 0; x < 2; ++x) {
        line("space", names[x], n, occupied[x], core);
    }
    line("nuclear", m.problem.nuclear_repulsion);
    for (std::size_t x = 0; x < 2; ++x) {
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q <= p; ++q) {
                R sum = 0;
                for (Index i = 0; i < c[x]->rows(); ++i) {
                    for (Index j = 0; j < c[x]->rows(); ++j) {
                        sum += (*c[x])(i, p) * m.reference.one_body(i, j) * (*c[x])(j, q);
                    }
                }
                line("h", names[x], p, q, sum);
                if (p != q) {
                    line("h", names[x], q, p, sum);
                }
            }
        }
    }
    // One quarter transform at a time; the elements are symmetrized by hand below.
    const auto transformed = [&](std::size_t x, std::size_t y) {
        auto w = Chain<R>::span(m.data.electron_repulsion);
        std::vector<R> from(w.begin(), w.end());
        for (int slot = 0; slot < 4; ++slot) { // the first index leaves, the last one enters
            const Matrix<R>& k = *c[slot < 2 ? x : y];
            std::vector<R> to(from.size());
            const Index rest = n * n * n;
            for (Index r = 0; r < rest; ++r) {
                for (Index p = 0; p < n; ++p) {
                    for (Index mu = 0; mu < n; ++mu) {
                        to[static_cast<std::size_t>(r + rest * p)] +=
                            k(mu, p) * from[static_cast<std::size_t>(mu + n * r)];
                    }
                }
            }
            from = std::move(to);
        }
        return from;
    };
    for (const auto& [x, y] : {std::array<std::size_t, 2>{0, 0}, {0, 1}, {1, 1}}) {
        const auto w = transformed(x, y);
        const auto at = [&](Index p, Index q, Index r, Index t) -> R {
            return w[static_cast<std::size_t>(p + n * (q + n * (r + n * t)))];
        };
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q < n; ++q) {
                for (Index r = 0; r < n; ++r) {
                    for (Index t = 0; t < n; ++t) {
                        Index i = std::max(p, q), j = std::min(p, q), k = std::max(r, t),
                              l = std::min(r, t);
                        if (x == y && std::pair{i, j} < std::pair{k, l}) {
                            std::swap(i, k);
                            std::swap(j, l);
                        }
                        line("eri", names[x], names[y], p, q, r, t, at(i, j, k, l));
                    }
                }
            }
        }
    }
    const auto vector = [&](const char* one, const char* two, const Amplitudes<R>& t) {
        const cc::detail::SpinBlocks<R> form(m.space());
        for (const bool single : {true, false}) {
            form.for_each([&](const cc::detail::Position& p) {
                if (p.single != single) {
                    return;
                }
                const std::size_t x = p.sigma == beta, y = p.tau == beta;
                const Index vx = n - occupied[x], vy = n - occupied[y];
                const R value = cc::detail::element(t, p);
                if (single) {
                    line(one, names[x], core + p.offset / vx, occupied[x] + p.offset % vx, value);
                } else {
                    const Index a = p.offset % vx, b = p.offset / vx % vy,
                                ij = p.offset / (vx * vy), ox = occupied[x] - core;
                    line(two, names[x], names[y], core + ij % ox, core + ij / ox, occupied[x] + a,
                         occupied[y] + b, value);
                }
            });
        }
    };
    vector("t1", "t2", s.amplitudes);
    line("reference", m.space().reference_energy);
    line("energy", s.total_energy);
    const auto e = triples(m.space(), m.backend, s, options);
    line("numeric", "triples", "doubles", e.connected);
    line("numeric", "triples", "singles", e.singles);
    line("numeric", "triples", "fock", e.fock);
    line("numeric", "triples", "total", e.correction);
    vector("omega1", "omega2", last.omega);
    std::cout << "end " << name << ' ' << count << '\n';
    std::cerr << name << ": residual " << s.history.back().residual << '\n';
}

template <RealScalar R> void all() {
    limits<R>();
    scales<R>();
    handover<R>();
    two_electrons<R>();
    unrestricted<R>();
    second_order<R>();
    resolution<R>();
    formulations<R>();
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string_view mode = argc > 1 ? argv[1] : "";
        if (mode == "types") {
            all<Binary32>();
            all<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            all<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (mode == "mpfr") {
            all<MultiPrecision>();
#endif
        } else if (mode == "water" && argc == 4) {
            water<Binary64>(argv[2], argv[3]);
        } else if (mode == "water-triples" && argc == 4) {
            water_triples<Binary64>(argv[2], argv[3]);
        } else if (mode == "dump" && argc == 3) {
            dump<Binary64>(argv[2]);
        } else {
            check(false, "usage: test_cc_molecules types|mpfr|water DATA R|2R|water-triples DATA "
                         "R|2R|dump NAME");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

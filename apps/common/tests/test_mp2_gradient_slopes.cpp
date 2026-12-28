// The gradient of second order against differences of energies with 512 bits, the evidence of
// docs/verification/mp2-gradients.md, "Energy differences" and "Tests of the gradient":
//   slopes     the table of molecules, every component; the gradient in binary64 besides
//   charge     the one-electron term alone: a point charge that acts on the electrons is moved
//   separated  two systems at 200 bohr: the correlation part of the whole minus those of the parts
//              against the correlation interaction energy
//   singular   OH and CH, whose response matrix has a null vector l: z and z + m l
//   pairs      a closed shell as ROHF against RHF, and symmetry on against off
//   cases      the list of the tests of the table, against the table: every component once
#include "mp2_gradient_cases.hpp"
#include "mp2_gradient_points.hpp"

#include "equation.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <set>
#include <sstream>

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;
using linalg::Vector;
using enum scf::Method;

#if defined(MAHOQC_ENABLE_MPFR)
using R = std::type_identity_t<MultiPrecision>;

// ---- the table ------------------------------------------------------------------------------

// The gradient in binary64 with the default thresholds against that with 512 bits.
void in_binary64(const Center<R>& center) {
    const Point<Binary64> p(center.recipe);
    (void)check_state(center.recipe, p);
    for (std::size_t c = 0; c < center.cores.size(); ++c) {
        const auto run = mp2_gradient_run<Binary64>(view(p), with<Binary64>(center.cores[c]));
        const auto& want = center.runs[c];
        const std::string what = center.what(center.cores[c]);
        check(math::abs(R(convert<R>(p.result.total) - center.point.result.total)) <
                  parse_decimal<R>("1e-9"),
              what + ": another determinant in binary64");
        R worst(0);
        for (Index a = 0; a < want.gradient.total.columns(); ++a)
            for (Index d = 0; d < 3; ++d)
                worst = math::max(worst, R(math::abs(R(convert<R>(run.gradient.total(d, a)) -
                                                       want.gradient.total(d, a)))));
        std::cout << what << ": binary64 apart by " << text(worst) << std::endl;
        check(worst <= parse_decimal<R>("1e-8"), what + ": the gradient in binary64");
    }
}

void slopes(const TableCase& given, const std::optional<std::size_t>& nucleus) {
    const Center<R> center(given.recipe, given.cores);
    for (std::size_t c = 0; c < center.cores.size(); ++c) {
        const auto& run = center.runs[c];
        const bool doubles = run.energy.same_spin + run.energy.opposite_spin != R(0);
        std::cout << center.what(center.cores[c]) << ": E_raw " << format_decimal(run.energy.total)
                  << ", largest component " << text(largest(run.gradient.total)) << ", doubles "
                  << doubles << std::endl;
        // The cation of H4 as ROHF with a core has singles alone.
        check(doubles == !(given.recipe.name == "h4-cation-rohf" && center.cores[c] == 1),
              "the doubles of the case");
        // An atom feels no force.
        check(given.recipe.elements.size() > 1 ||
                  largest(run.gradient.total) <= floor_of_differences<R>(),
              "the gradient of an atom");
    }
    in_binary64(center);
    std::vector<Component> components = components_of(given);
    if (nucleus)
        std::erase_if(components, [&](const Component& c) -> bool { return c.first != *nucleus; });
    check(!components.empty(), "no component");
    differences(center, components);
}

// The tests that CMake registers, "MODE CASE" with commas between them, hold every component of the
// table exactly once, and the table has the size of the plan.
void cases(const std::string& data, const std::string& registered) {
    std::set<std::string> found;
    std::istringstream list(registered);
    for (std::string one; std::getline(list, one, ',');) {
        const std::size_t space = one.find(' ');
        const std::string mode = one.substr(0, space);
        if (!mode.starts_with("slopes"))
            continue;
        const TableCase row = table_case(one.substr(space + 1), data);
        for (const auto& [atom, direction] : components_of(row))
            if (mode == "slopes" || std::stoul(mode.substr(7)) == atom)
                check(found
                          .insert(row.recipe.name + ' ' + std::to_string(atom) + ' ' +
                                  std::to_string(direction))
                          .second,
                      one + ": a component twice");
    }
    std::size_t rows = 0, components = 0, with_cores = 0;
    for (const TableCase& row : table_cases(data)) {
        // The higher state of NH2 is no row of the plan; with ROHF no test has it.
        const std::size_t here = components_of(row).size();
        if (row.recipe.name == "nh2-rohf-2a1")
            continue;
        components += here;
        if (row.recipe.name != "nh2-uhf-2a1") {
            ++rows;
            with_cores += here * row.cores.size();
        }
        for (const auto& [atom, direction] : components_of(row))
            check(found.contains(row.recipe.name + ' ' + std::to_string(atom) + ' ' +
                                 std::to_string(direction)),
                  row.recipe.name + ": a component without a test");
    }
    std::cout << rows << " rows, " << with_cores << " components with their cores; " << found.size()
              << " components in the tests\n";
    check(rows == 15 && with_cores == 169 && found.size() == components, "the table of the plan");
}

// ---- the one-electron term alone ------------------------------------------------------------

// A nucleus of charge one without functions is the point charge. Its repulsion with the nuclei is
// taken out of the energies, so that only the attraction integrals depend on its place.
void charge(const std::string& name) {
    Recipe recipe = name == "water" ? water() : name == "oh-uhf" ? hydroxyl(uhf) : amidogen(rohf);
    check(name == "water" || name == "oh-uhf" || name == "nh2-rohf", "wrong arguments");
    recipe.name += " with a charge";
    recipe.elements.push_back("H");
    recipe.positions.push_back({"1.25", "2.0", "2.5"});
    recipe.charge = 1; // the electrons of the molecule alone
    // The hole of OH is the orbital across the bond in the plane of the three nuclei. NH2 has no
    // plane with the charge; its state is near 2B1.
    if (name != "water")
        recipe.odd = {1, name == "oh-uhf" ? 1 : 0};
    const Center<R> center(recipe, {1});
    const std::size_t atom = recipe.elements.size() - 1;
    const Index at = static_cast<Index>(atom);
    const auto& run = center.runs.front();
    const auto terms = terms_of(run.gradient);
    // Nothing else depends on the place of the charge.
    for (std::size_t t = 0; t < 10; ++t)
        for (Index d = 0; d < 3; ++d)
            check(t == 0 || t == 1 || t == 5 || (*terms[t])(d, at) == R(0),
                  recipe.name + ": another term depends on the charge, " + term_names[t]);
    for (std::size_t direction = 0; direction < 3; ++direction) {
        std::array<Readings<R>, 2> energies;
        std::vector<Noise<R>> noise(1);
        noise[0].add(run);
        const R constant = center.point.problem.nuclear_repulsion;
        for (const int step : steps) {
            const auto x = center.displaced(atom, direction, step, noise);
            energies[0](step) = x.runs.front().energy.total - x.repulsion + constant;
            energies[1](step) = x.runs.front().corrected_energy - x.repulsion + constant;
        }
        const Index d = static_cast<Index>(direction);
        const R reference = (*terms[1])(d, at), correlation = (*terms[5])(d, at);
        std::cout << recipe.name << ", direction " << direction << ": reference " << text(reference)
                  << ", relaxed density " << text(correlation) << ", noise "
                  << text(noise[0].from_residual()) << " and "
                  << text(noise[0].from_rounding(center.functions())) << '\n';
        noise[0].check_below_floor(center.functions(), recipe.name);
        const R error = against(energies[0], R(reference + correlation), "E_raw", recipe.name);
        against(energies[1], R(reference + correlation), "E_rc", recipe.name);
        check(math::abs(correlation) > R(1000) * (energies[0].limit() + error),
              recipe.name + ": the relaxed density is not needed");
    }
}

// ---- two systems far apart ------------------------------------------------------------------

// Shells with a dipole transition on one of the atoms at least, so that there is a dispersion.
Recipe far_apart(const std::string& name, int part) { // 0: the whole
    const std::vector<std::array<std::string, 3>> places{
        {"0", "0", "0"}, {"0.5", "0.25", "1.25"}, {"120", "96", "128"}}; // 200 bohr
    const bool high = name != "h2-he";
    const std::vector<ShellText> molecule{{0, 0, {"1.6"}, {"1"}},
                                          {0, 0, {"0.3"}, {"1"}},
                                          {1, 0, {"1.6"}, {"1"}},
                                          {1, 0, {"0.3"}, {"1"}}};
    const std::vector<ShellText> atom{{2, 0, {high ? "1.6" : "2.4"}, {"1"}},
                                      {2, 0, {high ? "0.3" : "0.5"}, {"1"}},
                                      {2, 1, {high ? "0.4" : "0.9"}, {"1"}}};
    Recipe r;
    r.name = name + (part == 0 ? "" : part == 1 ? ", first part" : ", second part");
    r.method = !high ? rhf : name == "h2-h-uhf" ? uhf : rohf;
    if (part != 2) {
        r.elements = {"H", "H"};
        r.positions = {places[0], places[1]};
        r.shells = molecule;
    }
    if (part != 1) {
        r.elements.push_back(high ? "H" : "He");
        r.positions.push_back(places[2]);
        for (ShellText s : atom) {
            s.atom = std::ssize(r.elements) - 1;
            r.shells.push_back(s);
        }
        r.open = high ? 1 : 0;
    }
    return r;
}
void separated(const std::string& name) {
    check(name == "h2-he" || name == "h2-h-uhf" || name == "h2-h-rohf", "wrong arguments");
    const Center<R> whole(far_apart(name, 0), {0}), first(far_apart(name, 1), {0}),
        second(far_apart(name, 2), {0});
    const auto correlation = [](const R& hartree_fock, const Mp2GradientRun<R>& x) -> R {
        return x.corrected_energy - hartree_fock;
    };
    const auto at_center = [&](const Center<R>& x) {
        return correlation(x.point.result.total, x.runs.front());
    };
    const R energy = at_center(whole) - at_center(first) - at_center(second);
    std::cout << name << ": correlation interaction energy " << text(energy) << " hartree of "
              << text(at_center(whole)) << std::endl;
    R most(0);
    for (std::size_t atom = 0; atom < 3; ++atom)
        for (std::size_t direction = 0; direction < 3; ++direction) {
            const Center<R>&part = atom < 2 ? first : second, &other = atom < 2 ? second : first;
            const std::size_t local = atom < 2 ? atom : 0;
            const auto of = [&](const Center<R>& x, std::size_t a) -> R {
                const auto& g = x.runs.front().gradient;
                const Index d = static_cast<Index>(direction), n = static_cast<Index>(a);
                return g.total(d, n) - g.reference.total(d, n);
            };
            const R analytic = of(whole, atom) - of(part, local);
            Readings<R> apart;
            std::vector<Noise<R>> noise(1), own(1), rest(1);
            noise[0].add(whole.runs.front());
            own[0].add(part.runs.front());
            rest[0].add(other.runs.front());
            for (const int step : steps) {
                const auto x = whole.displaced(atom, direction, step, noise),
                           y = part.displaced(local, direction, step, own);
                apart(step) = correlation(x.hartree_fock, x.runs.front()) -
                              correlation(y.hartree_fock, y.runs.front()) - at_center(other);
            }
            noise[0].add(own[0]);
            noise[0].add(rest[0]);
            std::cout << name << ", nucleus " << atom << " direction " << direction << ": "
                      << text(analytic) << " of a correlation part of " << text(of(whole, atom))
                      << ", noise " << text(noise[0].from_residual()) << " and "
                      << text(noise[0].from_rounding(whole.functions())) << '\n';
            noise[0].check_below_floor(whole.functions(), name);
            const R error = against(apart, analytic, "the correlation interaction energy", name);
            std::cout << "  relative error " << text(R(error / math::abs(analytic))) << std::endl;
            most = math::max(most, R(math::abs(analytic)));
        }
    check(most > parse_decimal<R>("1e-20"), name + ": no interaction");
}

// ---- a response with a null vector ----------------------------------------------------------

// The conditions of a determinant, UHF f_ai of alpha and of beta (RSP-EQ-005), ROHF g_rp
// (RSP-EQ-012), in the order of the unknowns: the lower class outside, the upper one fastest.
// `c`: the orbitals of each spin; for ROHF the common ones twice.
Vector<R> conditions(const scf::ScfProblem<R>& p, scf::Method method,
                     const std::array<Matrix<R>, 2>& c) {
    using enum linalg::Transpose;
    const Index k = p.overlap.rows(), n = c[0].columns();
    const std::array<Index, 2> occupied{p.n_alpha, p.n_beta};
    std::array<Matrix<R>, 2> density, f;
    for (std::size_t s = 0; s < 2; ++s) {
        density[s] = Matrix<R>(k, k);
        const auto filled = c[s].block(0, 0, k, occupied[s]);
        linalg::multiply(none, transpose, R(1), filled, filled, R(0), density[s]);
        for (Index q = 0; q < k; ++q)
            for (Index m = 0; m < q; ++m)
                density[s](m, q) = density[s](q, m);
    }
    const auto fock = scf::spin_fock<R>(p, method, density[0], density[1], true);
    for (std::size_t s = 0; s < 2; ++s) {
        Matrix<R> half(k, n);
        f[s] = Matrix<R>(n, n);
        linalg::multiply(none, none, R(1), s == 0 ? fock.alpha : fock.beta, c[s], R(0), half);
        linalg::multiply(transpose, none, R(1), c[s], half, R(0), f[s]);
    }
    std::vector<R> out;
    const auto pairs = [&](Index lower, Index lower_end, Index upper, Index upper_end, bool alpha,
                           bool beta) {
        for (Index i = lower; i < lower_end; ++i)
            for (Index a = upper; a < upper_end; ++a)
                out.push_back(R((alpha ? f[0](a, i) : R(0)) + (beta ? f[1](a, i) : R(0))));
    };
    const Index alpha = occupied[0], beta = occupied[1];
    if (method == uhf) {
        pairs(0, alpha, alpha, n, true, false);
        pairs(0, beta, beta, n, false, true);
    } else {
        pairs(0, beta, alpha, n, true, true);      // closed and virtual
        pairs(beta, alpha, alpha, n, true, false); // open and virtual
        pairs(0, beta, beta, alpha, false, true);  // closed and open
    }
    Vector<R> x(std::ssize(out));
    for (Index i = 0; i < x.size(); ++i)
        x(i) = out[at(i)];
    return x;
}

// c (c^T s c)^(-1/2): no change but for orthonormality. The retained space is the whole one here.
Matrix<R> orthonormal(const Matrix<R>& c, linalg::ConstMatrixView<R> s) {
    using enum linalg::Transpose;
    const Index k = c.rows(), n = c.columns();
    Matrix<R> sc(k, n), g(n, n), scaled(n, n), root(n, n), out(k, n);
    linalg::multiply(none, none, R(1), s, c, R(0), sc);
    linalg::multiply(transpose, none, R(1), c, sc, R(0), g);
    Vector<R> values(n);
    linalg::symmetric_eigen(g.view(), values.view());
    for (Index q = 0; q < n; ++q)
        for (Index p = 0; p < n; ++p)
            scaled(p, q) = g(p, q) / math::sqrt(values(q));
    linalg::multiply(none, transpose, R(1), scaled, g, R(0), root);
    linalg::multiply(none, none, R(1), c, root, R(0), out);
    return out;
}

// The integrals of a point without an SCF.
struct Unsolved {
    system::Molecule<R> molecule;
    basis::BasisSet<R> set;
    integrals::IntegralSet<R> data;
    scf::ScfProblem<R> problem;
    Unsolved(const Recipe& r, const Positions<R>& where, const scf::ScfProblem<R>& center)
        : molecule(Point<R>::molecule_of(r, where)), set(Point<R>::basis_of(molecule, r)),
          data(Point<R>::integrals_of(molecule, set, r.kind)),
          problem{data.one_electron.overlap,
                  data.one_electron.kinetic_energy,
                  data.one_electron.nuclear_attraction,
                  {data.electron_repulsion.data(),
                   static_cast<std::size_t>(data.electron_repulsion.size())},
                  center.eri_shape,
                  center.n_alpha,
                  center.n_beta,
                  system::nuclear_repulsion_energy(molecule)} {}
    Unsolved(const Unsolved&) = delete;
    Unsolved& operator=(const Unsolved&) = delete;
};

void singular(const std::string& name, const std::string& data) {
    const bool oxygen = name.starts_with("oh-"), unrestricted = name.ends_with("-uhf");
    check(name == "oh-uhf" || name == "oh-rohf" || name == "ch-rohf", "wrong arguments");
    // Those of the tests of the response: UHF in STO-3G and ROHF in 6-31G. On the axis UHF in 6-31G
    // goes from the default start to the state with the hole in a sigma level.
    Recipe recipe{name,
                  {oxygen ? "O" : "C", "H"},
                  {{"0", "0", "0"},
                   {"0", "0",
                    !oxygen        ? "2.12"
                    : unrestricted ? "1.83"
                                   : "1.85"}},
                  {},
                  unrestricted ? uhf : rohf,
                  0,
                  1};
    recipe.basis = unrestricted ? "sto-3g" : "6-31g";
    recipe.data = data;
    recipe.odd = {oxygen ? 2 : 1, oxygen ? 1 : 0}; // 2Pi
    const Center<R> center(recipe, {1});
    const Point<R>& p = center.point;
    const auto& run = center.runs.front();
    const auto orbitals = response_view(run.reference);
    const auto mp2 =
        posthf::mp2_densities<R>(run.reference, p.problem, {posthf::KeptAmplitudes::active, 512});
    const auto densities = response_view(mp2);
    const response_gradient::detail::Equation<R> equation(orbitals, densities, p.problem, false);
    const Index size = equation.size();

    // z as the module finds it, and the null vector of the matrix.
    const auto found = linalg::solve_symmetric<R>(
        {[&](auto v, auto image) { equation.apply(v, image); },
         [&](auto v, auto image) { equation.precondition(v, image); }},
        equation.right_hand_side(),
        {run.response.response.threshold, center.options(1).response_iterations,
         run.response.response.resolution});
    check(found.outcome == linalg::SolverOutcome::solved &&
              found.residual == run.response.response.residual,
          name + ": another solution than that of the run");
    Matrix<R> matrix(size, size);
    for (Index c = 0; c < size; ++c) {
        Vector<R> unit(size), image(size);
        unit(c) = R(1);
        equation.apply(unit, image);
        for (Index r = 0; r < size; ++r)
            matrix(r, c) = image(r);
    }
    for (Index c = 0; c < size; ++c)
        for (Index r = 0; r < c; ++r)
            matrix(r, c) = matrix(c, r) = (matrix(r, c) + matrix(c, r)) / R(2);
    Vector<R> values(size);
    linalg::symmetric_eigen(matrix.view(), values.view());
    Index null = 0;
    for (Index i = 1; i < size; ++i)
        if (math::abs(values(i)) < math::abs(values(null)))
            null = i;
    R next = scalar_traits<R>::largest();
    for (Index i = 0; i < size; ++i)
        if (i != null)
            next = math::min(next, R(math::abs(values(i))));
    std::cout << name << ": eigenvalue " << text(values(null)) << ", next " << text(next)
              << ", s_z " << text(found.residual) << ", max|z| " << text(found.largest_element)
              << std::endl;
    check(math::abs(values(null)) < parse_decimal<R>("1e-80") && next > R(1) / R(1000),
          name + ": no null vector");

    // The derivatives of the conditions, with orbitals that follow the overlap alone.
    std::array<Matrix<R>, 2> c;
    for (std::size_t s = 0; s < 2; ++s)
        c[s] = (recipe.method == uhf ? run.reference.spins[s].coefficients
                                     : run.reference.common.coefficients)
                   .clone();
    check(p.reduction.dropped.columns() == 0, name + ": a dropped mode");
    const Vector<R> here = conditions(p.problem, recipe.method, c);
    check(here.size() == size, name + ": the number of conditions");
    for (Index i = 0; i < size; ++i)
        check(math::abs(here(i)) <= R(2) * run.response.measured.coupling,
              name + ": other conditions than those of the module");
    std::array<std::array<std::vector<Readings<R>>, 3>, 2> moved;
    for (std::size_t atom = 0; atom < 2; ++atom)
        for (std::size_t direction = 0; direction < 3; ++direction) {
            auto& readings = moved[atom][direction];
            readings.resize(at(size));
            for (const int step : steps) {
                auto where = center.where;
                where[atom][direction] += R(step) * half_step<R>();
                const Unsolved there(recipe, where, p.problem);
                std::array<Matrix<R>, 2> follow;
                for (std::size_t s = 0; s < 2; ++s)
                    follow[s] = orthonormal(c[s], there.problem.overlap);
                const Vector<R> g = conditions(there.problem, recipe.method, follow);
                for (Index i = 0; i < size; ++i)
                    readings[at(i)](step) = g(i);
            }
        }

    // l is null for the operator as well, not only for the matrix made symmetric above.
    Vector<R> image(size), direction_null(size);
    for (Index i = 0; i < size; ++i)
        direction_null(i) = matrix(i, null);
    equation.apply(direction_null, image);
    R left(0);
    for (Index i = 0; i < size; ++i)
        left = math::max(left, R(math::abs(image(i))));
    check(left < parse_decimal<R>("1e-80"), name + ": A l is not zero");

    // The same determinant with z, with z + m l, and with z + m v for a vector that is no null
    // vector: there the difference is not zero.
    const R m = R(5) / R(4);
    const Point<Binary64> narrow(recipe);
    const auto source = remembered(
        scf_gradient::detail::kernels<Binary64>(narrow.molecule, narrow.set, narrow.gradient.kind));
    struct Contracted {
        Matrix<R> total;
        Table scale;
        R residual;                // largest element of y - A z
        std::vector<Matrix<R>> ao; // D of each spin
    };
    const auto contracted = [&](const Vector<R>& z) -> Contracted {
        Vector<R> rest(size);
        equation.apply(z, rest);
        R residual(0);
        for (Index i = 0; i < size; ++i) {
            rest(i) = equation.right_hand_side()(i) - rest(i);
            residual = math::max(residual, R(math::abs(rest(i))));
        }
        auto relaxed = equation.relax(z, rest, false);
        auto g =
            contract_mp2(view(p), run.reference, mp2, relaxed, std::numeric_limits<Index>::max());
        const Terms scales = given_scales<Binary64>(
            source, narrow.molecule, given_of(relaxed, run.reference, mp2), Modes(p.reduction));
        Table sum(3, 2);
        for (const Table& t : scales)
            sum = plus(sum, t);
        return {std::move(g.total), std::move(sum), residual, std::move(relaxed.relaxed_ao)};
    };
    const Contracted first = contracted(found.solution);
    check(posthf::test::same_matrix(first.total, run.gradient.total),
          name + ": another gradient than that of the run");
    for (const bool along : {true, false}) {
        Vector<R> l(size), z(size);
        R norm(0);
        for (Index i = 0; i < size; ++i) {
            // Without a pattern of the molecule: chosen before the first run, no element is zero.
            l(i) = along ? matrix(i, null) : R(R(2 * static_cast<int>((5 * i) % 7) - 5) / R(16));
            z(i) = found.solution(i) + m * l(i);
            norm += math::abs(l(i));
        }
        const Contracted second = contracted(z);
        // The multipliers did change: along l the gradient alone would not show it.
        R moved_density(0);
        for (std::size_t s = 0; s < first.ao.size(); ++s)
            for (Index q = 0; q < first.ao[s].columns(); ++q)
                for (Index p_ = 0; p_ < first.ao[s].rows(); ++p_)
                    moved_density = math::max(
                        moved_density, R(math::abs(R(second.ao[s](p_, q) - first.ao[s](p_, q)))));
        std::cout << name << (along ? ", z + m l" : ", z + m v") << ": residual "
                  << text(second.residual) << ", relaxed density changed by up to "
                  << text(moved_density) << std::endl;
        check(moved_density > R(1) / R(100), name + ": the multipliers are the same");
        check(along == (second.residual <= found.residual + m * left + parse_decimal<R>("1e-150")),
              name + ": the residual of the changed multipliers");
        R largest_projection(0);
        for (std::size_t atom = 0; atom < 2; ++atom)
            for (std::size_t direction = 0; direction < 3; ++direction) {
                R projection(0), error(0), most(0);
                for (Index i = 0; i < size; ++i) {
                    const auto& x = moved[atom][direction][at(i)];
                    projection += l(i) * x.slope(1);
                    check(x.limit() < parse_decimal<R>("1e-40"),
                          name + ": differences without resolution");
                    error = math::max(error, x.limit());
                    most = math::max(most, R(math::abs(x.slope(1))));
                }
                const Index d = static_cast<Index>(direction), a = static_cast<Index>(atom);
                const R apart = second.total(d, a) - first.total(d, a),
                        limit = scalar_traits<R>::epsilon() *
                                    convert<R>(first.scale(d, a) + second.scale(d, a)) +
                                R(2) * m * norm * error,
                        off = math::abs(R(apart - R(2) * m * projection));
                std::cout << name << (along ? ", z + m l" : ", z + m v") << ", nucleus " << atom
                          << " direction " << direction << ": gradients apart by " << text(apart)
                          << ", projection of g_x " << text(projection) << " of elements up to "
                          << text(most) << ", off by " << text(off) << " limit " << text(limit)
                          << ", error of the projection " << text(R(norm * error)) << std::endl;
                check(off <= limit, name + ": not linear in the multipliers");
                // A displacement of one of two nuclei leaves the molecule linear.
                check(!along || math::abs(projection) <= norm * error,
                      name + ": the derivative is not unique");
                largest_projection = math::max(largest_projection, R(math::abs(projection)));
            }
        check(along || largest_projection > R(1) / R(1000), name + ": a vector that shows nothing");
    }
}

// ---- one closed shell in two forms, symmetry on and off -------------------------------------

// The gradients of two calculations of one determinant; `a` and `b` name the methods that were
// asked for. The limit is that of the type.
template <RealScalar T>
void apart(const std::string& what, const Mp2GradientRun<T>& a, scf::Method method_a,
           const Mp2GradientRun<T>& b, scf::Method method_b, const Point<T>& p, const Point<T>& q) {
    constexpr bool wide = std::is_same_v<T, R>;
    T worst(0);
    for (Index n = 0; n < a.gradient.total.columns(); ++n)
        for (Index d = 0; d < 3; ++d)
            worst =
                math::max(worst, T(math::abs(T(a.gradient.total(d, n) - b.gradient.total(d, n)))));
    const T energy = math::abs(T(a.corrected_energy - b.corrected_energy));
    check(a.reference.method == method_a && b.reference.method == method_b &&
              p.options.method == method_a && q.options.method == method_b,
          what + ": other methods than those to be compared");
    check(p.reduction.retained.columns() == q.reduction.retained.columns(),
          what + ": another retained space");
    // Frozen and active orbitals of every spin; a closed shell has one set for both.
    if constexpr (wide) {
        T sine(0);
        for (std::size_t s = 0; s < 2; ++s) {
            const posthf::SpinOrbitals<T>&x =
                      a.reference.spins[std::min(s, a.reference.spins.size() - 1)],
                  &y = b.reference.spins[std::min(s, b.reference.spins.size() - 1)];
            check(x.frozen.size() == y.frozen.size() && x.active.size() == y.active.size(),
                  what + ": another number of orbitals");
            for (const auto list :
                 {&posthf::SpinOrbitals<T>::frozen, &posthf::SpinOrbitals<T>::active})
                sine = math::max(sine, sine_squared<T>(Center<T>::columns(x.coefficients, x.*list),
                                                       Center<T>::columns(y.coefficients, y.*list),
                                                       p.data.one_electron.overlap));
        }
        check(sine < parse_decimal<T>("1e-200"), what + ": other occupied spaces, " + text(sine));
        std::cout << what << ": sine^2 of the spaces " << text(sine) << '\n';
        check_thresholds(p, a);
        check_thresholds(q, b);
    }
    std::cout << what << ", " << scalar_traits<T>::name << ": gradients apart by " << text(worst)
              << ", E_rc by " << text(energy) << ", r_F " << text(a.response.measured.coupling)
              << ' ' << text(b.response.measured.coupling) << ", s_z "
              << text(a.response.response.residual) << ' ' << text(b.response.response.residual)
              << std::endl;
    check(energy <= (wide ? floor_of_differences<T>() : parse_decimal<T>("1e-9")),
          what + ": another determinant");
    check(worst <= (wide ? floor_of_differences<T>() : parse_decimal<T>("1e-8")),
          what + ": another gradient");
}
void pairs(const std::string& which) {
    const auto run = []<RealScalar T>(const Point<T>& p, Index core) {
        auto o = with<T>(core);
        if constexpr (std::is_same_v<T, R>)
            o.response_threshold = p.options.orbital_gradient;
        return mp2_gradient_run<T>(view(p), o);
    };
    if (which == "closed") {
        Recipe closed = water(), open = closed;
        open.method = rohf;
        const Point<R> a(closed, positions<R>(closed), false, true),
            b(open, positions<R>(open), false, true);
        const Point<Binary64> c(closed), d(open);
        for (const Index core : {0, 1}) {
            const std::string what = "water, RHF and ROHF, core " + std::to_string(core);
            const auto x = run(a, core), y = run(b, core);
            const auto u = run(c, core), v = run(d, core);
            apart<R>(what, x, rhf, y, rohf, a, b);
            apart<Binary64>(what, u, rhf, v, rohf, c, d);
            for (const auto& [narrow, wide] : {std::pair{&u, &x}, std::pair{&v, &y}}) {
                R worst(0);
                for (Index n = 0; n < 3; ++n)
                    for (Index i = 0; i < 3; ++i)
                        worst = math::max(worst,
                                          R(math::abs(R(convert<R>(narrow->gradient.total(i, n)) -
                                                        wide->gradient.total(i, n)))));
                std::cout << what << ": binary64 from 512 bits by " << text(worst) << '\n';
                check(worst <= parse_decimal<R>("1e-8"), what + ": the gradient in binary64");
            }
        }
        return;
    }
    check(which == "water" || which == "nh2", "wrong arguments");
    Recipe r = symmetric_recipe(which == "water" ? rhf : rohf);
    if (which == "nh2")
        r.odd = {1, 0}; // 2B1
    const Point<R> on(r, positions<R>(r), true, true);
    Positions<R> projected;
    for (const auto& nucleus : on.molecule.nuclei())
        projected.push_back(nucleus.position);
    const Point<R> off(r, projected, false, true);
    check(on.adaptation() != nullptr && off.adaptation() == nullptr, "no symmetry");
    (void)check_state(r, on);
    (void)check_state(r, off);
    apart<R>(r.name + ", symmetry on and off", run(on, 1), r.method, run(off, 1), r.method, on,
             off);
}
#endif
} // namespace

// Usage: test_mp2_gradient_slopes DATA_DIRECTORY slopes[:NUCLEUS] CASE | charge CASE |
//        separated CASE | singular CASE | pairs CASE | cases LIST
int main(int argc, char** argv) {
    try {
        check(argc == 4, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = 512});
#if defined(MAHOQC_ENABLE_MPFR)
        const std::string data = argv[1], mode = argv[2], name = argv[3];
        if (mode == "slopes")
            slopes(table_case(name, data), std::nullopt);
        else if (mode.starts_with("slopes:"))
            slopes(table_case(name, data), std::stoul(mode.substr(7)));
        else if (mode == "charge")
            charge(name);
        else if (mode == "separated")
            separated(name);
        else if (mode == "singular")
            singular(name, data);
        else if (mode == "cases")
            cases(data, name);
        else {
            check(mode == "pairs", "wrong arguments");
            pairs(name);
        }
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

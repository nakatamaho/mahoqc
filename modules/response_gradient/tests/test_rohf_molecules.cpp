// The orbital response of ROHF on molecules, docs/verification/mp2-gradients.md, "Tests of the ROHF
// response": the dense matrix RSP-EQ-017 and its elimination with guard digits, RSP-EQ-118 with
// the numbers of the run, the reported values, OH and CH, whose matrix has a null vector, and Li3,
// whose symmetric determinant is no minimum.
#include "rohf_molecules.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;
using posthf::test::check;

template <RealScalar R> std::string text(const R& x) {
    std::ostringstream out;
    out << std::scientific << std::setprecision(1) << math::convert<Binary64>(x);
    return out.str();
}

// z of a run against the solution by elimination, element by element; the largest difference.
template <RealScalar R>
R elimination(Shares<R>& shares, const CommonDense<Guard<R>>& dense, const Vector<R>& z,
              const ScaleSet& scale, const R& sigma, const std::string& what) {
    using T = Twofold<Guard<R>>;
    const Guarded<Guard<R>> inverse = inverted(dense.matrix);
    R most(0), worst(0);
    for (Index i = 0; i < z.size(); ++i)
        most = math::max(most, R(math::abs(z(i))));
    const R dz = solution_error(convert<R>(row_norm(inverse).rounded()), sigma, scale, most);
    for (Index p = 0; p < z.size(); ++p) {
        T want(0);
        for (Index q = 0; q < z.size(); ++q)
            want += inverse(p, q) * dense.y[static_cast<std::size_t>(q)];
        const R off = convert<R>((want - T(convert<Guard<R>>(z(p)))).rounded());
        shares.at_most("z", off, dz, what);
        worst = math::max(worst, R(math::abs(off)));
    }
    return worst;
}

// Elements between species as reported: of both D and of Omega, with the common orbitals.
template <RealScalar R>
void species(Shares<R>& shares, const OpenResponse<R>& r, const RelaxedDensities<R>& x,
             const std::string& what) {
    const auto& common = r.reference.common;
    const ResponseValues<R>& m = x.measured;
    check(m.species_relaxed.has_value() == !common.labels.empty() &&
              m.species_energy_weighted.has_value() == !common.labels.empty(),
          what + ": reported species");
    if (common.labels.empty())
        return;
    const auto& s = r.molecule.m.problem.overlap;
    Matrix<R> overlap(s.rows(), s.columns());
    for (Index q = 0; q < s.columns(); ++q)
        for (Index p = 0; p < s.rows(); ++p)
            overlap(p, q) = s(p, q);
    using posthf::test::magnitudes, posthf::test::transposed;
    const Matrix<R> sc = sums(overlap, common.coefficients),
                    size = sums(magnitudes(overlap), magnitudes(common.coefficients));
    const R unit = R(64) * math::from_integer<R>(s.rows()) * scalar_traits<R>::epsilon();
    const auto between = [&](const Matrix<R>& a) {
        const Matrix<R> over = sums(transposed(sc), sums(a, sc)),
                        sizes = sums(transposed(size), sums(magnitudes(a), size));
        std::array<R, 2> out{};
        for (Index q = 0; q < over.columns(); ++q)
            for (Index p = 0; p < over.rows(); ++p)
                if (common.labels[static_cast<std::size_t>(p)].species !=
                    common.labels[static_cast<std::size_t>(q)].species) {
                    out[0] = math::max(out[0], R(math::abs(over(p, q))));
                    out[1] = math::max(out[1], sizes(p, q));
                }
        return out;
    };
    const auto a = between(x.relaxed_ao[0]), b = between(x.relaxed_ao[1]),
               c = between(x.energy_weighted);
    shares.at_most("reported", R(*m.species_relaxed - math::max(a[0], b[0])),
                   R(unit * math::max(a[1], b[1])), what);
    shares.at_most("reported", R(*m.species_energy_weighted - c[0]), R(unit * c[1]), what);
}

// The equation of a run with a multiple of the lowest eigenvector of A added to y.
template <RealScalar R>
linalg::SymmetricSolution<R>
along_lowest(const OpenResponse<R>& r, const RelaxedDensities<R>& x, const CommonRun<R>& run,
             const CommonSpectrum<Guard<R>>& spectrum, const R& share, const std::string& what) {
    Vector<R> y = run.equation.right_hand_side().clone();
    for (Index i = 0; i < y.size(); ++i)
        y(i) += share * convert<R>(spectrum.vectors(i, 0));
    auto found = linalg::solve_symmetric<R>(
        {[&](auto v, auto image) { run.equation.apply(v, image); },
         [&](auto v, auto image) { run.equation.precondition(v, image); }},
        y, {x.response.threshold, r.options.max_iterations, x.response.resolution});
    check(found.outcome == linalg::SolverOutcome::solved,
          what + ": a component along the lowest eigenvector");
    std::cout << "  with " << text(share) << " of the lowest eigenvector in y: steps "
              << found.iterations << ", max|z| " << text(found.largest_element)
              << ", negative curvature seen " << found.negative_curvature << ", nearly singular "
              << found.near_singular << std::endl;
    return found;
}

// A calculation whose outcome is recorded and is no condition: no convergence and a numerical
// failure are outcomes. Every other error, an internal one above all, is a failure of the test.
template <class F> void recorded(const std::string& what, F&& calculation) {
    std::cout << "  " << what;
    try {
        calculation();
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::not_converged &&
            error.kind() != ErrorKind::numerical_failure)
            throw;
        std::cout << ": " << error.what();
    }
    std::cout << std::endl;
}

// All comparisons that hold for every matrix, singular ones too. Returns the scales at z.
template <RealScalar R>
ScaleSet compared(Shares<R>& shares, const OpenResponse<R>& r, const RelaxedDensities<R>& x,
                  const CommonRun<R>& run, const CommonDense<Guard<R>>& dense,
                  const Propagation& own, const R& sigma, const std::string& what) {
    using G = Guard<R>;
    using T = Twofold<G>;
    const R e = scalar_traits<R>::epsilon();
    const Index size = run.equation.size();
    const Vector<R>& z = run.z();
    const auto near = [&](const std::string& kind, const R& value, const T& wanted, Real64 scale) {
        shares.at_most(kind, convert<R>((T(convert<G>(value)) - wanted).rounded()),
                       R(e * convert<R>(scale)), what);
    };
    shares.at_most("s_z", R(x.response.residual - sigma),
                   R(e * convert<R>(own.residual(narrowed(z)))), what);
    const ScaleSet scale = own.scales(narrowed(z));
    const response_gradient::detail::CommonRotations<R>& common = *run.equation.common();
    for (Index i = 0; i < size; ++i) {
        const std::size_t at = static_cast<std::size_t>(i);
        near("g", common.conditions()(i), dense.conditions[at], scale.conditions[at]);
        near("y", run.equation.right_hand_side()(i), dense.y[at], scale.right_hand_side[at]);
    }
    std::size_t next = 0;
    for (std::size_t s = 0; s < 2; ++s) {
        for (Index q = 0; q < dense.n; ++q)
            for (Index p = 0; p < dense.n; ++p)
                near("f^", common.projected(s)(p, q), dense.projected[s](p, q),
                     scale.projected[s](p, q));
        for (const Index m : r.orbitals.spins[s].frozen)
            for (const Index i : r.orbitals.spins[s].active)
                near("D_mi", x.relaxed[s](m, i), dense.fixed[s](m, i),
                     scale.core_multipliers[next++]);
    }
    // The product against the matrix from integrals over the orbitals.
    for (Index c = 0; c < size; ++c) {
        Vector<R> unit(size), image(size);
        unit(c) = R(1);
        run.equation.apply(unit, image);
        const std::vector<Binary64>& beta = own.unit_products()[static_cast<std::size_t>(c)];
        for (Index i = 0; i < size; ++i)
            near("A v", image(i), dense.matrix(i, c), beta[static_cast<std::size_t>(i)]);
    }
    Vector<R> rest(size);
    run.equation.apply(z, rest);
    for (Index i = 0; i < size; ++i)
        rest(i) = run.equation.right_hand_side()(i) - rest(i);
    common_relations(shares, r.orbitals, r.densities, run.equation, x, run.generalized, z, rest,
                     dense, scale, R(R(2) * sigma), "X-X^T", what);
    species(shares, r, x, what);
    return scale;
}

template <RealScalar R> void molecule(const OpenCase& c, const basis::DataLocation& library) {
    using G = Guard<R>;
    Shares<R> shares;
    std::vector<Matrix<R>> before; // D and Omega without symmetry
    for (const bool symmetric : {false, true}) {
        const Molecule<R> m(c.recipe, library, symmetric, c.basis, c.occupations);
        std::size_t next = 0;
        for (const Index core : {Index{0}, c.core}) {
            const std::string what =
                c.recipe.name + (symmetric ? ", symmetry" : "") + ", core " + std::to_string(core);
            const OpenResponse<R> r(m, core);
            const RelaxedDensities<R> x = r.call();
            const CommonRun<R> run = r.run(x, what);
            const CommonDense<G> dense = r.dense();
            const Propagation own = r.propagation();
            const R sigma = run.sigma(dense, run.z());
            const ScaleSet scale = compared(shares, r, x, run, dense, own, sigma, what);
            const CommonSpectrum<G> spectrum(dense.matrix);
            const G nearest = math::abs(spectrum.values(spectrum.smallest()));
            const R error = elimination(shares, dense, run.z(), scale, sigma, what);
            check(nearest > G(1) / G(200), what + ": a matrix that is nearly singular");
            Index negative = 0;
            for (Index i = 0; i < dense.size(); ++i)
                negative += spectrum.values(i) < G(0) ? 1 : 0;
            check(!x.response.negative_curvature || negative > 0,
                  what + ": negative curvature of a positive matrix");
            std::cout << scalar_traits<R>::name << ' ' << what << ": E "
                      << format_decimal(m.m.result.total) << " steps " << x.response.iterations
                      << " s_z " << text(x.response.residual) << " max|z| "
                      << text(x.response.largest_multiplier) << " error " << text(error)
                      << " lowest " << text(spectrum.values(0)) << " nearest zero " << text(nearest)
                      << " negative " << negative << " flags " << x.response.negative_curvature
                      << x.response.near_singular << " r_F " << text(x.measured.coupling)
                      << " SCF residual " << text(m.m.result.history.back().max_residual)
                      << " E_rc-E_raw " << text(x.energy_correction);
            // NH2 is no minimum, and its own y hides the direction. MINRES makes the residual along
            // the eigenvector smaller only with a negative Ritz value. The share is about 200 times
            // the threshold in binary32 and was chosen before the first run.
            const auto along = [&] {
                if (c.recipe.name != "nh2")
                    return;
                check(negative == 1, what + ": one negative eigenvalue");
                check(along_lowest(r, x, run, spectrum, R(R(1) / R(100)), what).negative_curvature,
                      what + ": the negative curvature is not seen");
            };
            if (symmetric) {
                const R unit = scalar_traits<R>::epsilon() * m.condition;
                std::cout << " species/(e cond): D " << text(R(*x.measured.species_relaxed / unit))
                          << " Omega " << text(R(*x.measured.species_energy_weighted / unit))
                          << " apart by";
            }
            // The same geometry with symmetry on and off, measured.
            const auto compare = [&](const Matrix<R>& a) {
                if (!symmetric) {
                    before.push_back(a.clone());
                    return;
                }
                R worst(0);
                const Matrix<R>& b = before.at(next++);
                for (Index q = 0; q < a.columns(); ++q)
                    for (Index p = 0; p < a.rows(); ++p)
                        worst = math::max(worst, R(math::abs(R(a(p, q) - b(p, q)))));
                std::cout << ' ' << text(worst);
            };
            for (const auto& d : x.relaxed_ao)
                compare(d);
            compare(x.energy_weighted);
            std::cout << std::endl;
            along();
        }
    }
    shares.print(c.recipe.name);
}

// A linear molecule with one unpaired electron in a pi level.
template <RealScalar R>
void singular(const OpenCase& c, const basis::DataLocation& library, bool symmetric) {
    using G = Guard<R>;
    using T = Twofold<G>;
    Shares<R> shares;
    const Molecule<R> m(c.recipe, library, symmetric, c.basis, c.occupations);
    for (const Index core : {Index{0}, c.core}) {
        const std::string what =
            c.recipe.name + (symmetric ? ", symmetry" : "") + ", core " + std::to_string(core);
        const OpenResponse<R> r(m, core);
        const RelaxedDensities<R> x = r.call();
        const CommonRun<R> run = r.run(x, what);
        const CommonDense<G> dense = r.dense();
        const Propagation own = r.propagation();
        const Vector<R>& z = run.z();
        const R sigma = run.sigma(dense, z);
        const ScaleSet scale = compared(shares, r, x, run, dense, own, sigma, what);
        const CommonSpectrum<G> spectrum(dense.matrix);
        const Index place = spectrum.smallest(), size = dense.size();
        G next = scalar_traits<G>::largest();
        for (Index i = 0; i < size; ++i)
            if (i != place)
                next = math::min(next, G(math::abs(spectrum.values(i))));
        Vector<R> l(size);
        std::vector<T> exact;
        std::array<G, 3> weight{}; // of the pairs vc, vo, oc
        for (Index i = 0; i < size; ++i) {
            l(i) = convert<R>(spectrum.vectors(i, place));
            exact.emplace_back(convert<G>(l(i)));
            const auto& spins = dense.at(i).spins;
            weight[spins[0] ? (spins[1] ? 0 : 1) : 2] +=
                spectrum.vectors(i, place) * spectrum.vectors(i, place);
        }
        // The turn of all orbitals about the axis, in the space of the pairs.
        const std::vector<G> turn = axial_turn(m, dense, r.orbitals.common.coefficients);
        G norm(0), along_turn(0);
        for (Index i = 0; i < size; ++i) {
            const G& v = turn[static_cast<std::size_t>(i)];
            norm += v * v;
            along_turn += v * spectrum.vectors(i, place);
        }
        const G outside =
            math::sqrt(math::abs(G(G(1) - along_turn * along_turn / norm))); // sine of the angle
        // Both are the same up to the residual of the SCF over the next eigenvalue.
        check(outside <= math::sqrt(convert<G>(scalar_traits<R>::epsilon())) * G(64),
              what + ": the null vector is not the turn about the axis, " + text(outside));

        T l_sum(0), image_sum(0), image_largest(0);
        for (const T& v : exact)
            l_sum += magnitude(v);
        for (const T& v : dense.product(exact, run.projected())) {
            image_sum += magnitude(v);
            if (image_largest < magnitude(v))
                image_largest = magnitude(v);
        }
        // |l y| <= |l|_1 sigma + |A l|_1 max|z| holds exactly for any z and a symmetric A.
        // Both have guard digits and are rounded at the end.
        const auto bound = [&](const T& residual, const R& most) -> R {
            const T sum = l_sum * residual + image_sum * T(convert<G>(most));
            return convert<R>(sum.rounded()) * (R(1) + R(4) * scalar_traits<R>::epsilon());
        };
        const auto along = [&](const Vector<R>& y) {
            T sum(0);
            for (Index i = 0; i < size; ++i)
                sum += exact[static_cast<std::size_t>(i)] * T(convert<G>(y(i)));
            return convert<R>(magnitude(sum).rounded());
        };
        const R l1 = convert<R>(l_sum.rounded()), al1 = convert<R>(image_sum.rounded()),
                tau = x.response.threshold;
        const Vector<R>& y = run.equation.right_hand_side();
        const R p = along(y);
        shares.at_most(
            "l y", p,
            bound(dense.residual(y, guards(z), run.projected()), x.response.largest_multiplier),
            what);
        std::cout << scalar_traits<R>::name << ' ' << what << ": eigenvalue "
                  << text(spectrum.values(place)) << ", next " << text(next)
                  << ", weights vc, vo, oc " << text(weight[0]) << ' ' << text(weight[1]) << ' '
                  << text(weight[2]) << ", off the turn " << text(outside) << ", |A l|_1 "
                  << text(al1) << ", |l y| " << text(p) << ", steps " << x.response.iterations
                  << ", s_z " << text(x.response.residual) << ", max|z| "
                  << text(x.response.largest_multiplier) << ", r_F " << text(x.measured.coupling)
                  << ", flags " << x.response.negative_curvature << x.response.near_singular
                  << '\n';
        check(math::abs(spectrum.values(place)) < next / G(100), what + ": no null vector");

        // z + l: another density that fulfils the same relation.
        Vector<R> other(size), rest(size);
        for (Index i = 0; i < size; ++i)
            other(i) = z(i) + l(i);
        run.equation.apply(other, rest);
        for (Index i = 0; i < size; ++i)
            rest(i) = y(i) - rest(i);
        std::vector<Matrix<R>> generalized;
        const RelaxedDensities<R> w = run.equation.relax(other, rest, false, &generalized);
        common_relations(shares, r.orbitals, r.densities, run.equation, w, generalized, other, rest,
                         dense, own.scales(narrowed(other)),
                         R(R(2) * (sigma + convert<R>(image_largest.rounded()))), "X-X^T, z + l",
                         what);
        R apart(0);
        for (std::size_t s = 0; s < 2; ++s)
            for (Index q = 0; q < w.relaxed_ao[s].columns(); ++q)
                for (Index a = 0; a < w.relaxed_ao[s].rows(); ++a)
                    apart = math::max(
                        apart, R(math::abs(R(w.relaxed_ao[s](a, q) - x.relaxed_ao[s](a, q)))));
        check(apart > R(1) / R(100), what + ": z + l gives the same density");

        // A component of y along l, brought in by Theta: y of a spin over its own orbitals is
        // U^T l U on its block, B_ia grows by twice that, and Theta = S C (C^T Theta) for a
        // part inside the space. A pair closed-virtual gets its part from alpha alone.
        for (const int factor : {4, 1024}) {
            OpenResponse<R> changed(m, core);
            const R size_of = R(factor) * l1 * tau;
            for (std::size_t s = 0; s < 2; ++s) {
                const auto& set = changed.reference.spins[s];
                const Index k = set.coefficients.rows(), n = set.coefficients.columns();
                Matrix<R> overlap(k, k), over(n, n);
                for (Index q = 0; q < k; ++q)
                    for (Index a = 0; a < k; ++a)
                        overlap(a, q) = m.m.problem.overlap(a, q);
                for (Index i = 0; i < size; ++i)
                    if (const auto& pair = dense.at(i); pair.spins[0] == (s == 0))
                        over(pair.r, pair.p) = l(i);
                const Matrix<R> sc = sums(overlap, set.coefficients),
                                own_part = sums(posthf::test::transposed(set.rotation),
                                                sums(over, set.rotation));
                for (Index i = 0; i < set.occupied; ++i)
                    for (Index a = set.occupied; a < n; ++a)
                        for (Index mu = 0; mu < k; ++mu)
                            changed.mp2.theta[s](mu, a) +=
                                R(2) * size_of * own_part(a, i) * sc(mu, i);
            }
            const Equation<R> equation(changed.orbitals, changed.densities, m.m.problem,
                                       changed.options.compensated);
            const R found = along(equation.right_hand_side());
            std::cout << "  component " << text(R(found / (l1 * tau))) << " |l|_1 tau: ";
            check(found >= size_of / R(2), what + ": the component is not there");
            try {
                const RelaxedDensities<R> v = changed.call();
                const CommonRun<R> again = changed.run(v, what);
                const T guarded_rest = dense.residual(equation.right_hand_side(), guards(again.z()),
                                                      again.projected());
                const R true_rest = convert<R>(guarded_rest.rounded()),
                        most = v.response.largest_multiplier;
                shares.at_most("l y, component", found, bound(guarded_rest, most), what);
                if (found >= R(4) * l1 * tau && true_rest <= R(2) * tau)
                    check(al1 * most >= R(2) * l1 * tau, what + ": a solution without growth");
                std::cout << "solved in " << v.response.iterations << " steps, max|z| "
                          << text(most) << ", flags " << v.response.negative_curvature
                          << v.response.near_singular << '\n';
            } catch (const Error& error) {
                // Only the two ways in which the solver gives up are an outcome here.
                const std::string_view why = error.what();
                if (!(error.kind() == ErrorKind::not_converged &&
                      why.starts_with("Orbital response: the response equation did not "
                                      "converge after ")) &&
                    !(error.kind() == ErrorKind::numerical_failure &&
                      why.starts_with("Orbital response: the response solver did not reach the "
                                      "threshold: ")))
                    throw;
                std::cout << why << '\n';
            }
        }
    }
    shares.print(c.recipe.name + ", null vector");
}

// Li3 (2B2) in 6-31G* with Cartesian d functions at the geometry of Lauderdale et al. (1992),
// which the published energy of the tests of cc uses too. The symmetric determinant is no minimum.
template <RealScalar R> void indefinite(const basis::DataLocation& library) {
    using G = Guard<R>;
    const std::string z = "4.30176393603174204875287869158";
    const auto recipe = [&](const std::string& x) {
        return Recipe{"li3",
                      {{"Li", {"0", "0", "0"}},
                       {"Li", {x, "0", z}},
                       {"Li", {"-3.25930362247921706486812974563", "0", z}}},
                      {},
                      0,
                      5,
                      4,
                      scf::Method::rohf,
                      0,
                      {{0, 0, {"1"}, {"1"}, "basis"}}}; // unused, asks for Cartesian functions
    };
    const auto occupations = [](const std::vector<scf::SpeciesBlock>& blocks) {
        scf::Allocation all;
        for (const auto& b : blocks)
            all.push_back(b.copies == 19   ? std::array<Index, 2>{3, 3}
                          : b.copies == 14 ? std::array<Index, 2>{2, 1}
                                           : std::array<Index, 2>{0, 0});
        return all;
    };
    Shares<R> shares;
    const std::string what = "li3";
    const Molecule<R> m(recipe("3.25930362247921706486812974563"), library, true, "6-31g*",
                        occupations);
    const OpenResponse<R> r(m, 0);
    const RelaxedDensities<R> x = r.call();
    const CommonRun<R> run = r.run(x, what);
    const CommonDense<G> dense = r.dense();
    const Propagation own = r.propagation();
    const R sigma = run.sigma(dense, run.z());
    // (1) The matrix with its signs, and the solution.
    const ScaleSet scale = compared(shares, r, x, run, dense, own, sigma, what);
    const R error = elimination(shares, dense, run.z(), scale, sigma, what);
    const CommonSpectrum<G> spectrum(dense.matrix);
    std::cout << what << ": E " << format_decimal(m.m.result.total) << ", unknowns " << dense.size()
              << ", eigenvalues " << text(spectrum.values(0)) << ' ' << text(spectrum.values(1))
              << ' ' << text(spectrum.values(2)) << ", steps " << x.response.iterations << ", s_z "
              << text(x.response.residual) << ", max|z| " << text(x.response.largest_multiplier)
              << ", error " << text(error) << ", flags " << x.response.negative_curvature
              << x.response.near_singular << '\n';
    check(spectrum.values(0) < G(-1) / G(100) && spectrum.values(1) > G(1) / G(100),
          "li3: one negative eigenvalue");
    // (2) The same matrix with a part of the lowest eigenvector added to y.
    along_lowest(r, x, run, spectrum, R(R(1) / R(10000)), what);
    shares.print("li3");
    // (3) One nucleus moved by 0.01 bohr out of the symmetry. The SCF starts from the core
    // Hamiltonian and from the occupied orbitals of (1), orthonormalized in the new overlap. Every
    // outcome is recorded, and one that fails does not keep the other from being tried.
    Unsolved<R> moved(recipe("3.26930362247921706486812974563"), library, "6-31g*");
    const Index k = m.m.problem.overlap.rows(), o = m.m.problem.n_alpha, c = m.m.problem.n_beta;
    const auto part = [&](const Matrix<R>& a, Index from, Index count) {
        Matrix<R> b(k, count);
        for (Index q = 0; q < count; ++q)
            for (Index p = 0; p < k; ++p)
                b(p, q) = a(p, from + q);
        return b;
    };
    Matrix<R> overlap(k, k);
    for (Index q = 0; q < k; ++q)
        for (Index p = 0; p < k; ++p)
            overlap(p, q) = moved.m.problem.overlap(p, q);
    const auto gram = [&](const Matrix<R>& a, const Matrix<R>& b) {
        return sums(posthf::test::transposed(a), sums(overlap, b));
    };
    const Matrix<R> before = part(m.m.result.coefficients, 0, o);
    Matrix<R> vectors = gram(before, before), root(o, o);
    Vector<R> values(o);
    linalg::symmetric_eigen(vectors.view(), values.view());
    for (Index q = 0; q < o; ++q)
        for (Index p = 0; p < o; ++p)
            for (Index i = 0; i < o; ++i)
                root(p, q) += vectors(p, i) * vectors(q, i) / math::sqrt(values(i));
    const scf::ScfGuess<R> guess{sums(before, root)};
    for (const bool core : {true, false}) {
        const std::string start = core ? "moved, from the core Hamiltonian" : "moved, from (1)";
        bool converged = false;
        recorded(start, [&] {
            moved.m.result = core ? scf::solve<R>(moved.m.problem, moved.m.options)
                                  : scf::solve<R>(moved.m.problem, moved.m.options, guess);
            converged = true;
            std::cout << ": E " << format_decimal(moved.m.result.total) << ", steps "
                      << moved.m.result.history.size()
                      << ", smallest singular values of the overlap of the closed and of the open "
                         "space with those of (1)";
            for (const auto& [from, count] : {std::pair<Index, Index>{0, c}, {c, o - c}}) {
                const Matrix<R> s = gram(part(guess.occupied, from, count),
                                         part(moved.m.result.coefficients, from, count));
                Matrix<R> square = sums(posthf::test::transposed(s), s);
                Vector<R> cosines(count);
                linalg::symmetric_eigen(square.view(), cosines.view());
                std::cout << ' ' << format_decimal(convert<Binary64>(R(math::sqrt(cosines(0)))));
            }
        });
        if (core || !converged)
            continue;
        recorded("  its response", [&] {
            const OpenResponse<R, Unsolved<R>> next(moved, 0);
            const CommonSpectrum<G> other(next.dense().matrix);
            std::cout << ": eigenvalues " << text(other.values(0)) << ' ' << text(other.values(1))
                      << ' ' << text(other.values(2)) << std::flush;
            const RelaxedDensities<R> w = next.call();
            std::cout << ", steps " << w.response.iterations << ", flags "
                      << w.response.negative_curvature << w.response.near_singular;
        });
    }
}
} // namespace

// Usage: test_rohf_molecules DATA_DIRECTORY binary32|binary64|binary128
//            NAME...|oh-on|oh-off|ch-on|ch-off|li3     (with symmetry on or off)
int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc > 3, "wrong arguments");
        basis::DataLocation library;
        library.environment_value = argv[1];
        const std::string_view mode = argv[2];
        for (int i = 3; i < argc; ++i) {
            const std::string_view name = argv[i];
            const auto run = [&]<RealScalar R>() {
                if (name == "li3")
                    return indefinite<R>(library);
                if (name.starts_with("oh-") || name.starts_with("ch-"))
                    return singular<R>(open_named(name.substr(0, 2)), library,
                                       name.ends_with("-on"));
                molecule<R>(open_named(name), library);
            };
            if (mode == "binary32")
                run.operator()<Binary32>();
            else if (mode == "binary64")
                run.operator()<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            else if (mode == "binary128")
                run.operator()<Binary128>();
#endif
            else
                check(false, "wrong type");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

// The orbital response on molecules, docs/verification/mp2-gradients.md, "Tests of the
// response": the dense matrix and its elimination with guard digits, RSP-EQ-111 with the numbers
// of the run, the reported values, OH, whose matrix has a null vector, and a closed shell that is
// no minimum.
#include "molecules.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;
using posthf::test::check, posthf::test::Shares;

template <RealScalar R> std::vector<Binary64> narrow(const Vector<R>& from) {
    std::vector<Binary64> out;
    for (Index i = 0; i < from.size(); ++i)
        out.push_back(math::convert<Binary64>(from(i)));
    return out;
}
template <RealScalar R> std::string text(const R& x) {
    std::ostringstream out;
    out << std::scientific << std::setprecision(1) << math::convert<Binary64>(x);
    return out.str();
}

// X - X^T of any z against 2 [f - epsilon, n + D] with the numbers of the run, element by element:
// propagated budget with z held fixed, and `outside` (2 sigma) between the spaces.
// Returns what the module makes of z, for further comparisons.
template <RealScalar R> struct Relaxed {
    RelaxedDensities<R> x;
    std::vector<Matrix<R>> generalized; // X over the orbitals
};
template <RealScalar R>
Relaxed<R> relation(Shares<R>& shares, const Response<R>& r, const Vector<R>& z,
                    const ScaleSet& scale, const R& outside, const std::string& kind,
                    const std::string& what) {
    using G = Guard<R>;
    using T = Twofold<G>;
    std::vector<Matrix<R>> generalized;
    RelaxedDensities<R> x = r.equation.relax(z, Vector<R>(z.size()), false, &generalized);
    for (std::size_t s = 0; s < generalized.size(); ++s) {
        const ResponseSpin<R>& set = r.orbitals.spins[s];
        const Index n = set.fock.rows(), o = set.occupied;
        const auto exact = [](const R& v) -> T { return T(convert<G>(v)); };
        Guarded<G> off(n, n), d(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                off(p, q) = exact(set.fock(p, q));
                if (p == q)
                    off(p, q) -= exact(set.energies(p));
                d(p, q) = exact(x.relaxed[s](p, q));
            }
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                T value(0);
                for (Index u = 0; u < n; ++u)
                    value += off(p, u) * d(u, q) - d(p, u) * off(u, q);
                const T filled(x.spin_summed ? 2 : 1);
                if (p >= o && q < o)
                    value += filled * off(p, q);
                if (p < o && q >= o)
                    value -= filled * off(p, q);
                const T found = exact(generalized[s](p, q)) - exact(generalized[s](q, p));
                R limit = scalar_traits<R>::epsilon() * convert<R>(scale.asymmetry[s](p, q));
                if ((p < o) != (q < o))
                    limit += outside;
                shares.at_most(kind, convert<R>((found - T(2) * value).rounded()), limit, what);
            }
    }
    return {std::move(x), std::move(generalized)};
}

// z of a run against the solution by elimination, element by element; the largest difference.
template <RealScalar R>
R elimination(Shares<R>& shares, const Response<R>& r, const RelaxedDensities<R>& x,
              const Vector<R>& z, const ScaleSet& scale, const R& sigma, const std::string& what) {
    using G = Guard<R>;
    const Index size = r.equation.size();
    const Guarded<G> inverse = r.dense.inverse();
    Twofold<G> norm(0);
    for (Index p = 0; p < size; ++p) {
        Twofold<G> row(0);
        for (Index q = 0; q < size; ++q)
            row += magnitude(inverse(p, q));
        if (norm < row)
            norm = row;
    }
    const R dz = convert<R>(norm.rounded()) *
                 (sigma + scalar_traits<R>::epsilon() *
                              (convert<R>(largest(scale.right_hand_side)) +
                               convert<R>(scale.matrix_norm) * x.response.largest_multiplier));
    R worst(0);
    for (Index p = 0; p < size; ++p) {
        Twofold<G> want(0);
        for (Index q = 0; q < size; ++q)
            want += inverse(p, q) * r.dense.y[static_cast<std::size_t>(q)];
        const R off = convert<R>((want - Twofold<G>(convert<G>(z(p)))).rounded());
        shares.at_most("z", off, dz, what);
        worst = math::max(worst, R(math::abs(off)));
    }
    return worst;
}

template <RealScalar R> void molecule(const Case& c, const basis::DataLocation& library) {
    using G = Guard<R>;
    Shares<R> shares;
    std::vector<Matrix<R>> before; // D and Omega without symmetry
    for (const bool symmetric : {false, true}) {
        const Molecule<R> m(c.recipe, library, symmetric);
        std::size_t next = 0;
        for (const Index core : {Index{0}, c.core}) {
            const std::string what =
                c.recipe.name + (symmetric ? ", symmetry" : "") + ", core " + std::to_string(core);
            const Response<R> r(m, core);
            const RelaxedDensities<R> x = r.run();
            const Vector<R> z = solution(r.orbitals, x);
            const R e = scalar_traits<R>::epsilon(), sigma = r.sigma(z);
            shares.at_most("s_z", R(x.response.residual - sigma),
                           R(e * convert<R>(r.propagation.residual(narrow(z)))), what);
            // The product against the matrix from integrals over the orbitals.
            const Index size = r.equation.size();
            for (Index at = 0; at < size; ++at) {
                Vector<R> unit(size), image(size);
                unit(at) = R(1);
                r.equation.apply(unit, image);
                const std::vector<Binary64>& beta =
                    r.propagation.unit_products()[static_cast<std::size_t>(at)];
                for (Index i = 0; i < size; ++i)
                    shares.at_most(
                        "A v",
                        convert<R>(
                            (Twofold<G>(convert<G>(image(i))) - r.dense.matrix(i, at)).rounded()),
                        R(e * convert<R>(beta[static_cast<std::size_t>(i)])), what);
            }
            const ScaleSet scale = r.propagation.scales(narrow(z));
            const Relaxed<R> again = relation(shares, r, z, scale, R(R(2) * sigma), "X-X^T", what);
            reported(shares, r.orbitals, r.densities, m.m.problem, r.options.compensated, x,
                     again.generalized, what);
            // The solution by elimination. Where rotations about an axis cost no energy, A has a
            // null vector up to the residual of the SCF and elimination is no reference.
            const Spectrum<G> spectrum(r.dense);
            const G nearest = math::abs(spectrum.values(spectrum.smallest()));
            const bool regular = nearest > G(1) / G(100);
            check(regular || c.recipe.name == "oh" || c.recipe.name == "o2",
                  what + ": a matrix that is nearly singular");
            std::string error = "none";
            if (regular) {
                error = text(elimination(shares, r, x, z, scale, sigma, what));
            }
            Index negative = 0;
            for (Index i = 0; i < size; ++i)
                negative += spectrum.values(i) < G(0) ? 1 : 0;
            check(!x.response.negative_curvature || negative > 0 || !regular,
                  what + ": negative curvature of a positive matrix");
            std::cout << scalar_traits<R>::name << ' ' << what << ": steps "
                      << x.response.iterations << " s_z " << text(x.response.residual) << " max|z| "
                      << text(x.response.largest_multiplier) << " error " << error << " lowest "
                      << text(spectrum.values(0)) << " nearest zero " << text(nearest) << " flags "
                      << x.response.negative_curvature << x.response.near_singular << " r_F "
                      << text(x.measured.coupling) << " f-e " << text(x.measured.level_defect)
                      << " E_rc-E_raw " << text(x.energy_correction);
            if (symmetric) {
                const R unit = e * m.condition;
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
        }
    }
    shares.print(c.recipe.name);
}

// Four hydrogen atoms near the corners of a stretched rectangle have two closed-shell solutions, in
// which one of two orbitals of similar energy is filled. The upper one is no minimum, and nothing
// of the symmetry hides the direction.
template <RealScalar R> void indefinite(const basis::DataLocation& library) {
    const Recipe recipe{"h4",
                        {{"H", {"0.1", "-0.1", "0.1"}},
                         {"H", {"2.4", "0.1", "-0.2"}},
                         {"H", {"-0.3", "3.0", "0.1"}},
                         {"H", {"2.1", "2.8", "0"}}},
                        {},
                        0,
                        2,
                        2,
                        scf::Method::rhf};
    Shares<R> shares;
    // A point that is no minimum repels the iteration, and whether the exchanged orbitals reach
    // it depends on the rounding of the kernel. The iteration therefore starts at the point: these
    // are its occupied orbitals from a run in binary128 that began with the exchange. They are a
    // start and no reference; what is tested follows from the converged result.
    const std::array<std::array<const char*, 4>, 2> start{
        {{"-3.33772675703356175746784451189045953e-01",
          "-4.18066213086811875286050200453701850e-01",
          "-3.85577174403528960245098385943244515e-01",
          "-3.82254700639061105434386628239882695e-01"},
         {"-7.48701261841689131357614125176989601e-01", "3.08004766925851394281376076946353155e-01",
          "-3.68401136154803935961498329769006375e-01",
          "7.14035291415375168119912385908374903e-01"}}};
    scf::ScfGuess<R> guess{Matrix<R>(4, 2)};
    for (Index i = 0; i < 2; ++i)
        for (Index mu = 0; mu < 4; ++mu)
            guess.occupied(mu, i) =
                parse_decimal<R>(start[static_cast<std::size_t>(i)][static_cast<std::size_t>(mu)]);
    Molecule<R> m(recipe, library, false);
    const R lower = m.m.result.total;
    m.m.result = scf::solve<R>(m.m.problem, m.m.options, guess);
    const Response<R> r(m, 0);
    const RelaxedDensities<R> x = r.run();
    const Vector<R> z = solution(r.orbitals, x);
    const R sigma = r.sigma(z);
    const Spectrum<Guard<R>> spectrum(r.dense);
    std::cout << scalar_traits<R>::name << " h4: energies " << format_decimal(lower) << ' '
              << format_decimal(m.m.result.total) << ", eigenvalues";
    for (Index i = 0; i < spectrum.values.size(); ++i)
        std::cout << ' ' << text(spectrum.values(i));
    std::cout << ", steps " << x.response.iterations << ", s_z " << text(x.response.residual)
              << '\n';
    check(m.m.result.total > lower + R(1) / R(100) &&
              spectrum.values(0) < -Guard<R>(1) / Guard<R>(100),
          "h4: the solution is a minimum");
    check(x.warnings == std::vector<std::string>{std::string(negative_curvature_warning)},
          "h4: warnings");
    const ScaleSet scale = r.propagation.scales(narrow(z));
    elimination(shares, r, x, z, scale, sigma, "h4");
    relation(shares, r, z, scale, R(R(2) * sigma), "X-X^T", "h4");
    shares.print("h4, no minimum");
}

template <RealScalar R> void singular(const basis::DataLocation& library) {
    using G = Guard<R>;
    using T = Twofold<G>;
    Shares<R> shares;
    const Case& c = named("oh");
    for (const bool symmetric : {true, false}) {
        const Molecule<R> m(c.recipe, library, symmetric);
        for (const Index core : {Index{0}, c.core}) {
            const std::string what = std::string("oh") + (symmetric ? ", symmetry" : "") +
                                     ", core " + std::to_string(core);
            const Response<R> r(m, core);
            const RelaxedDensities<R> x = r.run();
            const Spectrum<G> spectrum(r.dense);
            const Index place = spectrum.smallest(), size = r.equation.size();
            G next = scalar_traits<G>::largest();
            for (Index i = 0; i < size; ++i)
                if (i != place)
                    next = math::min(next, G(math::abs(spectrum.values(i))));
            Vector<R> l(size);
            std::vector<T> exact;
            for (Index i = 0; i < size; ++i) {
                l(i) = convert<R>(spectrum.vectors(i, place));
                exact.emplace_back(convert<G>(l(i)));
            }
            T l_sum(0), image_sum(0), image_largest(0);
            for (const T& v : exact)
                l_sum += magnitude(v);
            for (const T& v : r.dense.product(exact)) {
                image_sum += magnitude(v);
                if (image_largest < magnitude(v))
                    image_largest = magnitude(v);
            }
            // |l y| <= |l|_1 sigma + |A l|_1 max|z| holds exactly for any z. Both sides are equal
            // only if every element with a weight reaches its maximum with one sign, as an l with
            // one element can. Both have guard digits and are rounded at the end.
            const auto bound = [&](const T& sigma, const R& most) -> R {
                const T sum = l_sum * sigma + image_sum * T(convert<G>(most));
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
            const Vector<R> z = solution(r.orbitals, x);
            const R sigma = r.sigma(z), p = along(r.y());
            shares.at_most("l y", p,
                           bound(r.dense.residual(r.y(), guards(z)), x.response.largest_multiplier),
                           what);
            std::cout << scalar_traits<R>::name << ' ' << what << ": eigenvalue "
                      << text(spectrum.values(place)) << ", next " << text(next) << ", |A l|_1 "
                      << text(al1) << ", |l y| " << text(p) << ", steps " << x.response.iterations
                      << ", s_z " << text(x.response.residual) << ", max|z| "
                      << text(x.response.largest_multiplier) << ", r_F "
                      << text(x.measured.coupling) << ", flags " << x.response.negative_curvature
                      << x.response.near_singular << '\n';
            check(math::abs(spectrum.values(place)) < next / G(100), what + ": no null vector");

            // z and z + l: two densities, one relation.
            Vector<R> other(size);
            for (Index i = 0; i < size; ++i)
                other(i) = z(i) + l(i);
            relation(shares, r, z, r.propagation.scales(narrow(z)), R(R(2) * sigma), "X-X^T", what);
            const RelaxedDensities<R> y =
                relation(shares, r, other, r.propagation.scales(narrow(other)),
                         R(R(2) * (sigma + convert<R>(image_largest.rounded()))), "X-X^T, z + l",
                         what)
                    .x;
            R apart(0);
            for (std::size_t s = 0; s < y.relaxed_ao.size(); ++s)
                for (Index q = 0; q < y.relaxed_ao[s].columns(); ++q)
                    for (Index a = 0; a < y.relaxed_ao[s].rows(); ++a)
                        apart = math::max(
                            apart, R(math::abs(R(y.relaxed_ao[s](a, q) - x.relaxed_ao[s](a, q)))));
            check(apart > R(1) / R(100), what + ": z + l gives the same density");

            // A component of y along l, brought in by Theta: B_ia of the spin grows by twice the
            // element of l, since Theta = S C (C^T Theta) for a part inside the space.
            for (const int factor : {4, 1024}) {
                Response<R> changed(m, core);
                const R size_of = R(factor) * l1 * tau;
                Index at = 0;
                for (std::size_t s = 0; s < changed.mp2.theta.size(); ++s) {
                    const auto& set = changed.reference.spins[s];
                    const Index k = set.coefficients.rows(), n = set.coefficients.columns();
                    Matrix<R> overlap(k, k);
                    for (Index q = 0; q < k; ++q)
                        for (Index a = 0; a < k; ++a)
                            overlap(a, q) = m.m.problem.overlap(a, q);
                    const Matrix<R> sc = sums(overlap, set.coefficients);
                    for (Index i = 0; i < set.occupied; ++i)
                        for (Index a = set.occupied; a < n; ++a, ++at)
                            for (Index mu = 0; mu < k; ++mu)
                                changed.mp2.theta[s](mu, a) += R(2) * size_of * l(at) * sc(mu, i);
                }
                const Equation<R> equation(changed.orbitals, changed.densities, m.m.problem,
                                           changed.options.compensated);
                const R found = along(equation.right_hand_side());
                std::cout << "  component " << text(R(found / (l1 * tau))) << " |l|_1 tau: ";
                try {
                    const RelaxedDensities<R> w = changed.run();
                    const T guarded_rest = changed.dense.residual(
                        equation.right_hand_side(), guards(solution(changed.orbitals, w)));
                    const R rest = convert<R>(guarded_rest.rounded()),
                            most = w.response.largest_multiplier;
                    shares.at_most("l y, component", found, bound(guarded_rest, most), what);
                    if (found >= R(4) * l1 * tau && rest <= R(2) * tau)
                        check(al1 * most >= R(2) * l1 * tau, what + ": a solution without growth");
                    std::cout << "solved in " << w.response.iterations << " steps, max|z| "
                              << text(most) << ", flags " << w.response.negative_curvature
                              << w.response.near_singular << '\n';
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
    }
    shares.print("oh, null vector");
}
} // namespace

// Usage: test_response_molecules DATA_DIRECTORY binary32|binary64|binary128
// NAME...|singular|indefinite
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
                if (name == "singular")
                    singular<R>(library);
                else if (name == "indefinite")
                    indefinite<R>(library);
                else
                    molecule<R>(named(name), library);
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

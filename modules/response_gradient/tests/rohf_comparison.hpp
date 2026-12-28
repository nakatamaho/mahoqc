#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_ROHF_COMPARISON_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_ROHF_COMPARISON_HPP

// What the tests of ROHF compare on models and on molecules, with the numbers of a run.
// docs/verification/mp2-gradients.md, "Budgets of part B2".

#include "comparison.hpp"
#include "rohf_dense.hpp"

namespace mahoqc::response_gradient::test {
using posthf::test::Shares;

template <RealScalar R> std::vector<Binary64> narrowed(const Vector<R>& from) {
    std::vector<Binary64> out;
    for (Index i = 0; i < from.size(); ++i)
        out.push_back(math::convert<Binary64>(from(i)));
    return out;
}

// The parts of the public call, made once more here: the solution is not returned for ROHF. The
// public result must have the same bits, so that what holds for the parts holds for it.
template <RealScalar R> struct CommonRun {
    using G = Guard<R>;
    using Square = CommonDense<G>::Square;
    Equation<R> equation;
    linalg::SymmetricSolution<R> found;
    std::vector<Matrix<R>> generalized; // X over the orbitals of each spin
    RelaxedDensities<R> x;

    CommonRun(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
              const scf::ScfProblem<R>& problem, bool truncated, const ResponseOptions<R>& options,
              const RelaxedDensities<R>& call, const std::string& what)
        : equation(orbitals, densities, problem, options.compensated),
          found(solve(equation, options, orbitals.orbital_gradient)) {
        posthf::test::check(found.outcome == linalg::SolverOutcome::solved, what + ": not solved");
        const Vector<R>& y = equation.right_hand_side();
        Vector<R> rest(y.size());
        if (y.size() > 0)
            equation.apply(found.solution, rest);
        for (Index i = 0; i < y.size(); ++i)
            rest(i) = y(i) - rest(i);
        x = equation.relax(found.solution, rest, truncated, &generalized);
        const auto equal = [&](const auto& a, const auto& b) {
            return std::ranges::equal(a, b, posthf::test::same_matrix<R>);
        };
        const auto both = [&](const auto& a, const auto& b) -> bool {
            return a.has_value() == b.has_value() && (!a || same(*a, *b));
        };
        const ResponseValues<R>&m = x.measured, &n = call.measured;
        posthf::test::check(
            equal(x.relaxed, call.relaxed) && equal(x.relaxed_ao, call.relaxed_ao) &&
                same(x.energy_weighted, call.energy_weighted) &&
                same(x.energy_weighted_correlation, call.energy_weighted_correlation) &&
                both(x.truncation, call.truncation) &&
                both(x.truncation_correlation, call.truncation_correlation) &&
                x.energy_correction == call.energy_correction,
            what + ": the public call against its parts");
        posthf::test::check(
            m.coupling == n.coupling && m.level_defect == n.level_defect &&
                m.asymmetry == n.asymmetry && m.asymmetry_defect == n.asymmetry_defect &&
                m.spin_asymmetry == n.spin_asymmetry && m.species_relaxed == n.species_relaxed &&
                m.species_energy_weighted == n.species_energy_weighted,
            what + ": measured values of the parts");
        const ResponseSolution<R>& r = call.response;
        posthf::test::check(
            r.iterations == found.iterations && r.residual_checks == found.residual_checks &&
                r.residual == found.residual && r.largest_multiplier == found.largest_element &&
                r.negative_curvature == found.negative_curvature &&
                r.near_singular == found.near_singular,
            what + ": counts of the solver");
    }

    static linalg::SymmetricSolution<R> solve(const Equation<R>& equation,
                                              const ResponseOptions<R>& options,
                                              const R& orbital_gradient) {
        return linalg::solve_symmetric<R>(
            {[&](auto v, auto image) { equation.apply(v, image); },
             [&](auto v, auto image) { equation.precondition(v, image); }},
            equation.right_hand_side(),
            {math::min(options.threshold, default_response_options<R>().threshold),
             options.max_iterations, R(orbital_gradient / (R(1) / R(10)))});
    }
    const Vector<R>& z() const { return found.solution; }
    // f^ of the run as exact numbers.
    Square projected() const { return projected(equation); }
    static Square projected(const Equation<R>& of) {
        Square out;
        for (std::size_t s = 0; of.size() > 0 && s < 2; ++s)
            out[s] = guarded<G>(linalg::ConstMatrixView<R>(of.common()->projected(s)));
        return out;
    }
    R sigma(const CommonDense<G>& dense, const Vector<R>& given) const {
        if (equation.size() == 0)
            return R(0);
        return convert<R>(
            dense.residual(equation.right_hand_side(), guards(given), projected()).rounded());
    }
};

// delta z of a run: N_A (sigma + e (max x_y + x_A max|z|)).
template <RealScalar R>
R solution_error(const R& norm, const R& sigma, const ScaleSet& scale, const R& most) {
    return norm *
           (sigma + scalar_traits<R>::epsilon() * (convert<R>(largest(scale.right_hand_side)) +
                                                   convert<R>(scale.matrix_norm) * most));
}

// sigma of a public call for any reference, formed with guard digits.
template <RealScalar R>
R run_residual(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
               const scf::ScfProblem<R>& problem, bool truncated, const ResponseOptions<R>& options,
               const RelaxedDensities<R>& x, const std::string& what) {
    if (orbitals.method == scf::Method::rohf) {
        const CommonRun<R> run(orbitals, densities, problem, truncated, options, x, what);
        return run.sigma(CommonDense<Guard<R>>(orbitals, densities, problem), run.z());
    }
    const Equation<R> equation(orbitals, densities, problem, options.compensated);
    return residual(Dense<Guard<R>>(orbitals, densities, problem), equation.right_hand_side(),
                    solution(orbitals, x));
}

// The largest row sum of |m|.
template <RealScalar G> Twofold<G> row_norm(const Guarded<G>& m) {
    Twofold<G> norm(0);
    for (Index p = 0; p < m.rows; ++p) {
        Twofold<G> row(0);
        for (Index q = 0; q < m.columns; ++q)
            row += magnitude(m(p, q));
        if (norm < row)
            norm = row;
    }
    return norm;
}

// X - X^T summed over the spins in the common orbitals against the commutators of RSP-EQ-118 with
// the numbers of the run, `outside` (2 sigma) on the pairs; without `outside` against the whole
// relation, whose residual is then a part of the value, and only its rounding is allowed: that is
// for a vector that is no solution. And the condition for the orbitals of
// each spin alone, Theta + 2 f D' minus its transpose against 2 [delta, D']. The reported largest
// elements are compared with those found here, within the rounding of their sums.
template <RealScalar R>
void common_relations(Shares<R>& shares, const ResponseOrbitals<R>& orbitals,
                      const CorrelationDensities<R>& densities, const Equation<R>& equation,
                      const RelaxedDensities<R>& x, const std::vector<Matrix<R>>& generalized,
                      const Vector<R>& z, const Vector<R>& residuals,
                      const CommonDense<Guard<R>>& dense, const ScaleSet& scale,
                      const std::type_identity_t<std::optional<R>>& outside,
                      const std::string& kind, const std::string& what) {
    using G = Guard<R>;
    using T = Twofold<G>;
    const Index n = dense.n, k = dense.k;
    const R e = scalar_traits<R>::epsilon(), unit = R(64) * math::from_integer<R>(k) * e;
    const auto exact = [](const R& v) -> T { return T(convert<G>(v)); };
    const auto rounded = [](const T& v) -> R { return convert<R>(v.rounded()); };
    Guarded<G> sum(n, n), expected(n, n), size(n, n), pair_part(n, n);
    std::array<R, 2> own{};
    R own_size(0), size_of_z(0);
    Matrix<G> pairs(n, n);
    for (std::size_t s = 0; s < 2; ++s) {
        const ResponseSpin<R>& set = orbitals.spins[s];
        const Index o = set.occupied;
        const auto inside = [o](Index p, Index q) { return (p < o) == (q < o); };
        const Guarded<G> u = guarded<G>(set.rotation), back = transposed(u);
        const auto turned = [&](const Guarded<G>& m) { return times(times(u, m), back); };
        const auto absolute = [](Guarded<G> m) {
            for (T& v : m.values)
                v = magnitude(v);
            return m;
        };
        const Guarded<G> whole = guarded<G>(linalg::ConstMatrixView<R>(generalized[s]));
        const Guarded<G> over = turned(whole),
                         over_size = times(times(absolute(u), absolute(whole)), absolute(back));
        // n + Z, and what the projection took off.
        Guarded<G> density(n, n), removed(n, n);
        for (Index i = 0; i < o; ++i)
            density(i, i) = T(1);
        for (Index i = 0; i < dense.size(); ++i)
            if (const auto& [r, p, spins] = dense.at(i); spins[s]) {
                density(r, p) = density(p, r) = exact(z(i));
                removed(r, p) = removed(p, r) =
                    dense.fock[s](r, p) - exact(equation.common()->projected(s)(r, p));
            }
        const Guarded<G> left = times(removed, density), right = times(density, removed);
        // The rounding of f inside the spaces.
        Guarded<G> delta(n, n);
        const Guarded<G> fixed = guarded<G>(linalg::ConstMatrixView<R>(equation.fixed_part()[s]));
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                if (inside(p, q)) {
                    delta(p, q) = exact(set.fock(p, q));
                    if (p == q)
                        delta(p, q) -= exact(set.energies(p));
                }
        // The scales take f as exactly zero between two different orbitals of a space. Where it is
        // delta, its products with D' round as well: the rule of a product, of second order in e.
        const Guarded<G> delta_size = times(absolute(delta), absolute(fixed));
        Guarded<G> off = times(delta, fixed);
        const Guarded<G> other = times(fixed, delta);
        // For f as computed, symmetric up to rounding only, T - T^T is 2 (delta D' - D' delta^T).
        const Guarded<G> own_other = times(fixed, transposed(delta));
        Guarded<G> own_off(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                own_off(p, q) = off(p, q) - own_other(p, q);
                off(p, q) = inside(p, q) ? off(p, q) - other(p, q) : T(0);
            }
        const Guarded<G> off_common = turned(off);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                sum(p, q) += over(p, q);
                size(p, q) += over_size(p, q);
                expected(p, q) += left(p, q) - right(p, q) + off_common(p, q);
            }
        // Theta + 2 f D' by sums of this test in the type of the run.
        const auto copied = [](linalg::ConstMatrixView<R> m) {
            Matrix<R> c(m.rows(), m.columns());
            for (Index q = 0; q < m.columns(); ++q)
                for (Index p = 0; p < m.rows(); ++p)
                    c(p, q) = m(p, q);
            return c;
        };
        const Matrix<R> c = copied(set.coefficients), theta = copied(densities.sets[s].theta),
                        f = copied(set.fock), &d = equation.fixed_part()[s];
        const Matrix<R> b = sums(posthf::test::transposed(c), theta), fd = sums(f, d),
                        b_size = sums(posthf::test::magnitudes(posthf::test::transposed(c)),
                                      posthf::test::magnitudes(theta)),
                        fd_size = sums(posthf::test::magnitudes(f), posthf::test::magnitudes(d));
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                if (!inside(p, q) || p == q)
                    continue;
                const R value = (b(p, q) + R(2) * fd(p, q)) - (b(q, p) + R(2) * fd(q, p));
                shares.at_most("spaces", R(value - rounded(T(2) * own_off(p, q))),
                               R(e * convert<R>(scale.spaces[s](p, q)) +
                                 R(2) * unit * rounded(delta_size(p, q) + delta_size(q, p))),
                               what);
                own[s] = math::max(own[s], R(math::abs(value)));
                own_size = math::max(own_size, R(b_size(p, q) + b_size(q, p) +
                                                 R(2) * (fd_size(p, q) + fd_size(q, p))));
            }
    }
    for (Index i = 0; i < dense.size(); ++i) {
        const auto& [r, p, spins] = dense.at(i);
        pairs(r, p) = pairs(p, r) = G(1);
        size_of_z = math::max(size_of_z, R(math::abs(z(i))));
        pair_part(r, p) = exact(residuals(i));
        pair_part(p, r) = -exact(residuals(i));
    }
    R most(0), defect(0), most_size(0);
    for (Index q = 0; q < n; ++q)
        for (Index p = 0; p < n; ++p) {
            const T found = sum(p, q) - sum(q, p), wanted = T(2) * expected(p, q),
                    rest = T(2) * pair_part(p, q);
            R limit = e * convert<R>(scale.asymmetry[0](p, q));
            // The residual is that of a run: its rounding is that of y - A v.
            if (!outside)
                limit += R(2) * e *
                         (convert<R>(largest(scale.right_hand_side)) +
                          convert<R>(scale.matrix_norm) * size_of_z);
            else if (pairs(p, q) != G(0))
                limit += *outside;
            shares.at_most(kind, rounded(outside ? found - wanted : found - wanted + rest), limit,
                           what);
            most = math::max(most, R(math::abs(rounded(found))));
            defect = math::max(defect, R(math::abs(rounded(found - wanted + rest))));
            most_size = math::max(most_size,
                                  R(rounded(size(p, q) + size(q, p)) + math::abs(rounded(wanted))));
        }
    const ResponseValues<R>& m = x.measured;
    posthf::test::check(m.spin_asymmetry.has_value(), what + ": values for each spin");
    shares.at_most("reported", R(m.asymmetry - most), R(unit * most_size), what);
    // F over the common orbitals is formed again here, so that its rounding counts as well.
    shares.at_most("reported", R(m.asymmetry_defect - defect),
                   R(unit * most_size + e * convert<R>(largest(scale.asymmetry[0].values))), what);
    for (std::size_t s = 0; s < 2; ++s)
        shares.at_most("reported", R((*m.spin_asymmetry)[s] - own[s]), R(unit * own_size), what);
    R level(0);
    for (const auto& set : orbitals.spins)
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                if ((p < set.occupied) == (q < set.occupied))
                    level = math::max(
                        level, R(math::abs(R(set.fock(p, q) - (p == q ? set.energies(p) : R(0))))));
    posthf::test::check(m.level_defect == level,
                        what + ": reported difference of f and the levels");
    R coupling(0);
    for (Index i = 0; i < dense.size(); ++i)
        coupling = math::max(coupling, R(math::abs(equation.common()->conditions()(i))));
    posthf::test::check(m.coupling == coupling, what + ": reported largest condition");
}

} // namespace mahoqc::response_gradient::test

#endif

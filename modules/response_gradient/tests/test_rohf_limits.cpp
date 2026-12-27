// The contract of the response of ROHF where it goes beyond that of RHF and UHF, which
// test_response_limits.cpp tests for all three: the common orbitals and U as a form, models with
// one pair of each kind whose numbers are known by hand, shares too small for the budgets of the
// fixture, the action of the preconditioner, the gate of each spin, and both ends of the range.
// docs/verification/mp2-gradients.md, "Tests of the ROHF response"; docs/design/mp2-gradients.md,
// "Response of ROHF".
#include "equation.hpp"
#include "handmade.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <functional>
#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;
using response_gradient::detail::CommonRotations;
using response_gradient::detail::Equation;
using response_gradient::detail::PairPreconditioner;
using enum ErrorKind;

template <RealScalar R> R fraction(int p, int q) { return R(p) / R(q); }
// For numbers of the size of one with a few roundings: a step of the solver has square roots. Set
// on 2026-12-28 after a result, where equality had been expected; no rule for zeros in general.
template <RealScalar R> bool near(const R& a, const R& b) {
    return math::abs(R(a - b)) <= R(16) * scalar_traits<R>::epsilon();
}

// ---- the common orbitals and U as a form ----------------------------------------------------
template <RealScalar R> void forms(const JsonValue& file) {
    const auto wrong = [&](const char* name, const std::string& what, auto&& change) {
        Model<R> m(named(file, name));
        change(m);
        reject([&] { m.run(); }, "Orbital response: inconsistent " + what, internal_error);
    };
    // Every other division of the orbitals into classes, those with the right sum included.
    for (const char* name : {"rohf-three-open", "rohf-closed", "rohf-no-closed"}) {
        Model<R> m(named(file, name));
        const CommonData<R>& c = m.common;
        const std::array<Index, 3> right{c.closed, c.open, c.virtuals};
        for (Index closed = -1; closed <= m.n; ++closed)
            for (Index open = -1; open <= m.n; ++open)
                for (Index virtuals = -1; virtuals <= m.n; ++virtuals) {
                    if (std::array{closed, open, virtuals} == right)
                        continue;
                    m.common.closed = closed;
                    m.common.open = open;
                    m.common.virtuals = virtuals;
                    reject([&] { m.run(); }, "Orbital response: inconsistent common orbitals",
                           internal_error);
                }
    }
    for (const char* name : {"rohf-dropped", "rohf-closed"}) {
        wrong(name, "common orbitals", [](auto& m) { m.common.c = Matrix<R>(m.k, m.n - 1); });
        wrong(name, "common orbitals", [](auto& m) { m.common.c = Matrix<R>(m.k + 1, m.n); });
        wrong(name, "common orbitals", [](auto& m) { m.common.c = Matrix<R>(); });
        // More beta than alpha electrons.
        wrong(name, "common orbitals", [](auto& m) {
            m.n_alpha = 1;
            m.common.open = 1 - m.n_beta;
            m.common.virtuals = m.n - 1;
        });
        // More alpha electrons than orbitals, and fewer than no beta electrons.
        wrong(name, "common orbitals", [](auto& m) {
            m.n_alpha = m.n + 1;
            m.common.open = m.n_alpha - m.n_beta;
            m.common.virtuals = -1;
        });
        wrong(name, "common orbitals", [](auto& m) {
            m.n_beta = m.common.closed = -1;
            m.common.open = m.n_alpha + 1;
        });
        // The densities summed over the spins, in one set or in two.
        wrong(name, "form of the densities", [](auto& m) { m.spin_summed = true; });
        {
            const Model<R> m(named(file, name));
            CorrelationDensities<R> one = m.densities();
            one.sets.pop_back();
            reject(
                [&] {
                    relaxed_densities<R>(m.orbitals(), one, m.problem(), m.reduction, nullptr,
                                         m.options);
                },
                "Orbital response: inconsistent form of the densities", internal_error);
        }
        wrong(name, "common orbitals", [](auto& m) { m.method = scf::Method::uhf; });
        for (const std::size_t set : {0U, 1U}) {
            wrong(name, "orbitals", [&](auto& m) { m.spins[set].rotation = Matrix<R>(); });
            wrong(name, "orbitals",
                  [&](auto& m) { m.spins[set].rotation = Matrix<R>(m.n, m.n - 1); });
            wrong(name, "orbitals",
                  [&](auto& m) { m.spins[set].rotation = Matrix<R>(m.n + 1, m.n); });
            // Each place between the spaces of this spin, and no other.
            Model<R> m(named(file, name));
            auto& u = m.spins[set].rotation;
            const Index o = m.spins[set].occupied;
            for (Index q = 0; q < m.n; ++q)
                for (Index p = 0; p < m.n; ++p) {
                    const R before = u(p, q);
                    u(p, q) += scalar_traits<R>::smallest_normal() + before;
                    if ((p < o) != (q < o))
                        reject([&] { m.run(); },
                               "Orbital response: inconsistent elements of the rotation of a spin",
                               internal_error);
                    else
                        m.run();
                    u(p, q) = before;
                }
            // Singles are part of D(0), but not of a frozen orbital and not in one triangle alone.
            const std::string elements = "elements of the density correction";
            const auto single = [&](Index i, bool both) {
                wrong(name, elements, [&](auto& x) {
                    auto& d = x.spins[set].correction;
                    d(x.n - 1, i) = R(7);
                    d(i, x.n - 1) = both ? R(7) : R(5);
                });
            };
            single(m.spins[set].frozen.front(), true);
            single(m.spins[set].active.front(), false);
        }
    }
}

// Whole copies of a species inside each class of the common orbitals. A copy between the closed and
// the open orbitals lies inside the occupied space of alpha, one between the open and the virtual
// ones inside the virtual space of beta: the labels of the spins do not show it.
template <RealScalar R> void labels() {
    symmetry::Adaptation<R> adapted;
    adapted.blocks = {{"a", 1, 4, 0, false}, {"e", 2, 1, 4, false}};
    const auto with_copy_at = [](Index first) {
        std::vector<scf::OrbitalLabel> out;
        for (Index p = 0, copy = 0; p < 6; ++p)
            if (p == first || p == first + 1)
                out.push_back({1, 0, p - first});
            else
                out.push_back({0, copy++, 0});
        return out;
    };
    const auto run = [&](Index common, bool given) {
        const std::vector<R> levels{R(0), R(0), R(1), R(1), R(2), R(2)};
        Input<R> x = open_hand<R>(2, 2, 2, {levels, levels});
        x.common.labels = with_copy_at(common);
        for (auto& s : x.spins)
            s.labels = with_copy_at(4);
        if (!given)
            x.common.labels.clear();
        relaxed_densities<R>(x.orbitals(), x.densities(), x.problem(), x.reduction, &adapted,
                             x.options);
    };
    const std::string text = "Orbital response: inconsistent orbital labels";
    for (Index first = 0; first < 5; ++first)
        if (first % 2 == 0)
            run(first, true);
        else
            reject([&] { run(first, true); }, text, internal_error);
    reject([&] { run(0, false); }, text, internal_error);
    Input<R> x = open_hand<R>(1, 1, 1, {std::vector<R>{R(0), R(1), R(2)}, {R(0), R(1), R(2)}});
    x.common.labels.resize(3); // without an adaptation
    reject([&] { x.run(); }, text, internal_error);
}

// ---- models with one pair -------------------------------------------------------------------
// One pair of each kind: closed-virtual, open-virtual, closed-open. The element of A is `matrix`
// for the spins that turn together, by (rr|pp), and y is one.
struct Kind {
    const char* name;
    Index closed, open, virtuals;
    std::array<bool, 2> spins;
};
const std::array<Kind, 3> kinds{{{"closed-virtual", 1, 0, 1, {true, true}},
                                 {"open-virtual", 0, 1, 1, {true, false}},
                                 {"closed-open", 1, 1, 0, {false, true}}}};
template <RealScalar R> Input<R> pair(const Kind& kind, const R& matrix) {
    // Gaps of one and three; the operator of closed-virtual has their sum.
    Input<R> x = open_hand<R>(kind.closed, kind.open, kind.virtuals,
                              {std::vector<R>{R(0), R(1)}, {R(0), R(3)}});
    const R gap(kind.spins[0] ? (kind.spins[1] ? 4 : 1) : 3), spins(kind.spins[0] + kind.spins[1]);
    repulsion<R>(x, {0, 0, 1, 1}, R((gap - matrix) / spins));
    for (std::size_t s = 0; s < 2; ++s)
        if (kind.spins[s])
            x.spins[s].theta(0, 1) = R(2) / spins;
    return x;
}

template <RealScalar R> void single_pairs() {
    const std::vector<std::string> none, negative{std::string(negative_curvature_warning)},
        singular{std::string(near_singular_warning)};
    const R tau = scf::default_options<R>().orbital_gradient;
    for (const Kind& kind : kinds) {
        // The physical f has elements between the two orbitals, which A must not see. Those of
        // closed-virtual are g and a half difference; the exact zeros of f^ hold for the others.
        const auto coupled = [&](Input<R> x) {
            fock<R>(x, 0, 1, 0, fraction<R>(1, 4));
            fock<R>(x, 1, 1, 0, fraction<R>(1, 2));
            return x;
        };
        const R g = fraction<R>(kind.spins[0] + 2 * kind.spins[1], 4);
        for (const R& matrix : {R(2), R(-2)}) {
            const RelaxedDensities<R> x = coupled(pair<R>(kind, matrix)).run();
            const R z = R(1) / matrix;
            const std::string what = std::string(kind.name) + ", A = " + format_decimal(matrix);
            check(x.response.iterations == 1 && near(x.response.residual, R(0)) &&
                      near(x.response.largest_multiplier, R(math::abs(z))),
                  what + ": one step");
            for (std::size_t s = 0; s < 2; ++s)
                check((kind.spins[s] ? near(x.relaxed[s](1, 0), z) : x.relaxed[s](1, 0) == R(0)) &&
                          x.relaxed[s](0, 1) == x.relaxed[s](1, 0),
                      what + ": D holds z in the spins of the pair alone");
            check(near(x.energy_correction, R(R(2) * z * g)) && x.measured.coupling == g,
                  what + ": the correction has g and not f of one spin");
            check(x.warnings == (matrix < R(0) ? negative : none), what + ": warnings");
            check(near(x.measured.asymmetry_defect, R(0)), what + ": RSP-EQ-118");
        }
        // The preconditioner is the gap of the kind, so that this A gives a Ritz value of 2 tau.
        const R gap(kind.spins[0] ? (kind.spins[1] ? 4 : 1) : 3);
        for (const R& matrix : {R(gap * (R(2) * tau)), R(-(gap * (R(2) * tau)))}) {
            const RelaxedDensities<R> x = pair<R>(kind, matrix).run();
            check(x.warnings == singular && x.response.near_singular &&
                      !x.response.negative_curvature,
                  std::string(kind.name) + ": nearly singular");
        }
        // Both at once need two eigenvalues.
        {
            Input<R> x = open_hand<R>(kind.closed, kind.open + (kind.virtuals ? 0 : 1),
                                      kind.virtuals ? 2 : 0,
                                      {std::vector<R>{R(0), R(1), R(1)}, {R(0), R(1), R(1)}});
            const R spins(kind.spins[0] + kind.spins[1]);
            repulsion<R>(x, {0, 0, 1, 1}, R(R(1) - R(2) * tau));
            repulsion<R>(x, {0, 0, 2, 2}, R(2));
            for (std::size_t s = 0; s < 2; ++s)
                for (const Index a : {1, 2})
                    if (kind.spins[s])
                        x.spins[s].theta(0, a) = R(2) / spins;
            check(x.run().warnings == std::vector<std::string>{negative[0], singular[0]},
                  std::string(kind.name) + ": both warnings");
        }
        // The singles alone. Without integrals y is minus the commutator, -gap d, so that z = -d
        // takes the singles out of D again; RSP-EQ-120 and the text below it.
        for (std::size_t s = 0; s < 2; ++s) {
            if (!kind.spins[s])
                continue;
            Input<R> x = pair<R>(kind, R(0));
            x.eri.assign(x.eri.size(), R(0));
            for (auto& spin : x.spins)
                spin.theta = Matrix<R>(2, 2);
            const R d = fraction<R>(3, 8), own(s == 0 ? 1 : 3);
            x.spins[s].correction(1, 0) = x.spins[s].correction(0, 1) = d;
            const Vector<R> y = [&] {
                const auto o = x.orbitals();
                const auto c = x.densities();
                const auto p = x.problem();
                return Equation<R>(o, c, p, false).right_hand_side().clone();
            }();
            check(y.size() == 1 && y(0) == -own * d, std::string(kind.name) + ": commutator");
            const RelaxedDensities<R> found = x.run();
            const R z = -own * d / gap;
            for (std::size_t t = 0; t < 2; ++t) {
                const R wanted = (t == s ? d : R(0)) + (kind.spins[t] ? z : R(0));
                check(near(found.relaxed[t](1, 0), wanted),
                      std::string(kind.name) + ": z is added to the singles");
            }
        }
    }
}

// The multipliers of the core with their coupling to the singles, for each spin. Of f the element
// with the virtual row is read.
template <RealScalar R> void core() {
    for (const std::size_t set : {0U, 1U}) {
        // Two closed and one virtual orbital; the first one is frozen in this spin alone.
        const std::vector<R> levels{R(0), R(1), R(3)};
        Input<R> x = open_hand<R>(2, 0, 1, {levels, levels});
        freeze<R>(x, set, 1);
        auto& s = x.spins[set];
        s.fock(2, 0) = fraction<R>(1, 4);
        s.fock(0, 2) = R(9);
        s.correction(1, 2) = s.correction(2, 1) = fraction<R>(1, 2);
        s.theta(0, 1) = fraction<R>(3, 4);
        s.theta(1, 0) = R(0);
        const auto orbitals = x.orbitals();
        const auto densities = x.densities();
        const auto problem = x.problem();
        const Equation<R> equation(orbitals, densities, problem, false);
        // (3/4 + 2 (1/4) (1/2)) / (2 (1 - 0))
        check(equation.fixed_part()[set](0, 1) == fraction<R>(1, 2) &&
                  equation.fixed_part()[set](1, 0) == fraction<R>(1, 2) &&
                  equation.fixed_part()[1 - set](0, 1) == R(0),
              "a multiplier with singles");
    }
}

// The conditions are the elements with the row of the later class, as f_ai for RHF and UHF, and an
// element that differs from its partner is seen in the defect.
template <RealScalar R> void unsymmetric_fock() {
    for (const Kind& kind : kinds) {
        Input<R> x = pair<R>(kind, R(1));
        for (auto& s : x.spins) {
            s.fock_ao(1, 0) = s.fock(1, 0) = fraction<R>(1, 4);
            s.fock_ao(0, 1) = s.fock(0, 1) = fraction<R>(1, 2);
        }
        const R g = fraction<R>(kind.spins[0] + kind.spins[1], 4);
        const RelaxedDensities<R> y = x.run();
        check(y.measured.coupling == g && near(y.energy_correction, R(R(2) * g)) &&
                  y.measured.asymmetry_defect >= fraction<R>(1, 8),
              std::string(kind.name) + ": an unsymmetric Fock matrix");
    }
}

// f far from the levels inside the spaces, where it is of the size of rounding in a calculation:
// the relation RSP-EQ-118 with the part below it, and the condition of each spin alone. D(0) is
// diagonal inside the spaces, so that it fits to the levels, and has singles. In the first of two
// models the largest antisymmetric element of alpha is one of the virtual space and that of beta
// one of the occupied space, in the second the other way round.
template <RealScalar R> void levels_that_differ() {
    for (const std::size_t first : {0U, 1U}) {
        const std::vector<R> levels{R(0), R(2), R(4), R(7), R(9)};
        Input<R> x = open_hand<R>(3, 0, 2, {levels, levels});
        freeze<R>(x, 0, 1);
        freeze<R>(x, 1, 1);
        std::array<Matrix<R>, 2> off;
        for (std::size_t s = 0; s < 2; ++s) {
            const bool particles = s == first;
            const R sign(s == 0 ? 1 : -1);
            // Inside the spaces, frozen orbital 0 included.
            fock<R>(x, s, 1, 0, R(sign * fraction<R>(1, 16)));
            fock<R>(x, s, 2, 0, fraction<R>(1, 32));
            const R size = fraction<R>(s == 0 ? 4 : 5, 32);
            fock<R>(x, s, 2, 1, R(R(particles ? 1 : 3) * size));
            fock<R>(x, s, 4, 3, R(R(particles ? 3 : 1) * size));
            // Between them.
            for (Index i = 0; i < 3; ++i)
                for (Index a = 3; a < 5; ++a) {
                    fock<R>(x, s, a, i, R(sign * fraction<R>(static_cast<int>(2 * i + a), 32)));
                    if (i > 0)
                        x.spins[s].correction(a, i) = x.spins[s].correction(i, a) = fraction<R>(
                            static_cast<int>(i + 3 * a + static_cast<Index>(s)) % 5 + 1, 16);
                }
            for (Index p = 1; p < 5; ++p)
                x.spins[s].correction(p, p) = fraction<R>(static_cast<int>(p < 3 ? -p : p), 4);
            // The singles need a Theta for MPG-EQ-005, here in one triangle of each space.
            auto& spin = x.spins[s];
            for (Index q = 1; q < 5; ++q)
                for (Index p = 1; p < q; ++p) {
                    if ((p < 3) != (q < 3))
                        continue;
                    R sum(0);
                    for (Index r = 0; r < 5; ++r)
                        if ((r < 3) != (p < 3))
                            sum += spin.fock(p, r) * spin.correction(r, q) -
                                   spin.correction(p, r) * spin.fock(r, q);
                    spin.theta(p, q) = -R(2) * sum;
                }
        }
        const auto orbitals = x.orbitals();
        const auto densities = x.densities();
        const auto problem = x.problem();
        const Equation<R> equation(orbitals, densities, problem, false);
        const RelaxedDensities<R> y = x.run();
        check(near(R(y.measured.asymmetry_defect / R(8)), R(0)) &&
                  y.measured.level_defect == fraction<R>(15, 32),
              "RSP-EQ-118 with f that is not diagonal");
        const std::array<R, 2>& found = *y.measured.spin_asymmetry;
        check(math::abs(R(found[0] - found[1])) > fraction<R>(1, 1024), "two spins alike");
        for (std::size_t s = 0; s < 2; ++s) {
            // 2 [f - epsilon, D'] inside each space, element by element.
            std::array<R, 2> most{};
            const Matrix<R>& d = equation.fixed_part()[s];
            for (Index p = 0; p < 5; ++p)
                for (Index q = 0; q < p; ++q) {
                    if ((p < 3) != (q < 3))
                        continue;
                    R sum(0);
                    for (Index r = 0; r < 5; ++r)
                        if ((r < 3) == (p < 3) && r != p)
                            sum += x.spins[s].fock(p, r) * d(r, q);
                    for (Index r = 0; r < 5; ++r)
                        if ((r < 3) == (p < 3) && r != q)
                            sum -= d(p, r) * x.spins[s].fock(r, q);
                    R& largest = most[p < 3 ? 0 : 1];
                    largest = math::max(largest, R(math::abs(R(R(2) * sum))));
                }
            check(near(found[s], math::max(most[0], most[1])),
                  "antisymmetric part inside the spaces");
            check(s == first ? most[1] > most[0] + fraction<R>(1, 16)
                             : most[0] > most[1] + fraction<R>(1, 16),
                  "the space with the largest element");
        }
    }
}

// ---- small shares ----------------------------------------------------------------------------
// The budgets of the fixture are far above a small relative error, and above an element left out
// because it is small. In these models every number is a small integer times `unit` or one of the
// levels, each element has a few terms of one size, and no result is rounded in any type. So the
// rounding scale is zero, and the comparison is for equality. The smaller unit is far below the
// rounding of the levels.
template <RealScalar R> std::array<R, 2> units() {
    const R e = scalar_traits<R>::epsilon();
    return {R(1), R(e * e)};
}

// One orbital of each class, no integrals. f_vc is 3 u for alpha and u for beta, or the other way
// round: f^ has u and -u. This couples vo and oc in A, once through each spin.
template <RealScalar R> void small_half_difference() {
    for (const R& unit : units<R>())
        for (const bool exchanged : {false, true}) {
            Input<R> x =
                open_hand<R>(1, 1, 1, {std::vector<R>{R(0), R(1), R(4)}, {R(0), R(2), R(7)}});
            fock<R>(x, exchanged ? 1 : 0, 2, 0, R(R(3) * unit));
            fock<R>(x, exchanged ? 0 : 1, 2, 0, unit);
            const R half = exchanged ? R(-unit) : unit;
            const auto orbitals = x.orbitals();
            const auto densities = x.densities();
            const auto problem = x.problem();
            const Equation<R> equation(orbitals, densities, problem, false);
            for (const std::size_t s : {0U, 1U}) {
                const Matrix<R>& f = equation.common()->projected(s);
                const R wanted = s == 0 ? half : R(-half);
                check(f(2, 0) == wanted && f(0, 2) == wanted, "a small half difference in f^");
            }
            check(equation.common()->conditions()(0) == R(4) * unit, "a small condition");
            // The unknowns are vc, vo, oc.
            const std::array<std::array<R, 3>, 3> matrix{
                {{R(11), R(0), R(0)}, {R(0), R(3), R(-half)}, {R(0), R(-half), R(2)}}};
            for (Index c = 0; c < 3; ++c) {
                Vector<R> given(3), image(3);
                given(c) = R(1);
                equation.apply(given, image);
                for (Index r = 0; r < 3; ++r)
                    check(image(r) == matrix[at(r)][at(c)], "the coupling by a half difference");
            }
        }
}

// One closed and one virtual orbital and one dropped function, the last one. Its row of M is
// Theta + 2 F D, by hand, with the reference part 2 F P in the total. All of it is of the size of
// `unit`, and the parts of the two spins differ.
template <RealScalar R> void small_dropped_row() {
    const R half = fraction<R>(1, 2);
    for (const R& unit : units<R>()) {
        const std::vector<R> levels{R(0), R(1)};
        Input<R> x = open_hand<R>(1, 0, 1, {levels, levels}, 1);
        std::array<R, 2> correlation{}, reference{};
        for (const std::size_t s : {0U, 1U}) {
            auto& spin = x.spins[s];
            const R f = s == 0 ? unit : R(R(3) * unit);
            for (const Index p : {0, 1}) {
                // -1/2 for the hole, 1/2 for the particle.
                const R d = p == 0 ? R(-half) : half, theta = R(static_cast<int>(5 + p)) * unit;
                spin.fock_ao(2, p) = spin.fock_ao(p, 2) = f;
                spin.correction(p, p) = d;
                spin.theta(2, p) = theta;
                correlation[at(p)] += theta + R(2) * f * d;
            }
            reference[0] += R(2) * f;
        }
        const RelaxedDensities<R> y = x.run();
        check(y.truncation.has_value() && y.response.iterations == 0, "a dropped function");
        for (const Index p : {0, 1})
            check((*y.truncation_correlation)(2, p) == correlation[at(p)] &&
                      (*y.truncation)(2, p) == correlation[at(p)] + reference[at(p)],
                  "a small row of the matrix of the dropped modes");
        check(correlation[0] == R(6) * unit && correlation[1] == R(16) * unit &&
                  reference[0] == R(8) * unit,
              "the numbers of the model");
    }
}

// The two-electron part and the singles of a multiplier in the same way: (10|00) = u with
// D_00 = 1 for alpha and 2 for beta gives G_10 = 3 u - u and 3 u - 2 u; and
// (3 u + 2 (u/4) 2) / (2 (1 - 0)) = 2 u.
template <RealScalar R> void small_terms() {
    const std::vector<R> levels{R(0), R(1), R(3)};
    for (const R& unit : units<R>()) {
        Input<R> x = open_hand<R>(1, 0, 1, {std::vector<R>{R(0), R(1)}, {R(0), R(1)}});
        repulsion<R>(x, {1, 0, 0, 0}, unit);
        for (const std::size_t s : {0U, 1U})
            x.spins[s].correction(0, 0) = R(s == 0 ? 1 : 2);
        const auto right_hand_side = [](const Input<R>& of) {
            const auto orbitals = of.orbitals();
            const auto densities = of.densities();
            const auto problem = of.problem();
            return R(Equation<R>(orbitals, densities, problem, false).right_hand_side()(0));
        };
        check(right_hand_side(x) == R(-3) * unit, "a small two-electron part of y");
        for (const std::size_t set : {0U, 1U}) {
            Input<R> y = open_hand<R>(2, 0, 1, {levels, levels});
            freeze<R>(y, set, 1);
            auto& s = y.spins[set];
            s.fock(2, 0) = s.fock(0, 2) = unit / R(4);
            s.correction(1, 2) = s.correction(2, 1) = R(2);
            s.theta(0, 1) = R(3) * unit;
            const auto orbitals = y.orbitals();
            const auto densities = y.densities();
            const auto problem = y.problem();
            check(Equation<R>(orbitals, densities, problem, false).fixed_part()[set](0, 1) ==
                      R(2) * unit,
                  "a small multiplier with singles");
        }
    }
}

// ---- the preconditioner -----------------------------------------------------------------------
// The action of M^-1 against the function 1 / max(|K|, floor) of K = 1 x h_u - h_l x 1, which is
// formed and diagonalized as a whole. The function changes by at most |dK| / floor^2, so that the
// rounding of both ways, 64 N e |K| with the order N of K, and that of the products give
// 64 N e (1 + |K| / floor) / floor times the sum of |R|: fixed before the first run.
template <RealScalar R>
void same_action(const Matrix<R>& upper, const Matrix<R>& lower, const R& floor,
                 const std::function<void(linalg::ConstVectorView<R>, linalg::VectorView<R>)>& own,
                 const std::string& what) {
    const Index u = upper.rows(), l = lower.rows(), n = u * l;
    Matrix<R> whole(n, n);
    R norm(0);
    for (Index q = 0; q < n; ++q)
        for (Index p = 0; p < n; ++p) {
            const Index a = p % u, i = p / u, b = q % u, j = q / u;
            whole(p, q) = (i == j ? upper(a, b) : R(0)) - (a == b ? lower(i, j) : R(0));
        }
    for (Index p = 0; p < n; ++p) {
        R row(0);
        for (Index q = 0; q < n; ++q)
            row += math::abs(whole(p, q));
        norm = math::max(norm, row);
    }
    Vector<R> values(n);
    linalg::symmetric_eigen(whole.view(), values.view());
    const R unit = R(64) * math::from_integer<R>(n) * scalar_traits<R>::epsilon() *
                   (R(1) + norm / floor) / floor;
    Matrix<R> action(n, n);
    for (Index c = 0; c < n; ++c) {
        Vector<R> given(n), image(n);
        given(c) = R(1);
        own(given, image);
        for (Index r = 0; r < n; ++r) {
            R wanted(0);
            for (Index k = 0; k < n; ++k)
                wanted += whole(r, k) * whole(c, k) / math::max(R(math::abs(values(k))), floor);
            check(math::abs(R(image(r) - wanted)) <= unit, what + ": action");
            action(r, c) = image(r);
        }
    }
    // Symmetric, and positive for a vector of any signs.
    R form(0);
    for (Index q = 0; q < n; ++q)
        for (Index p = 0; p < n; ++p) {
            check(math::abs(R(action(p, q) - action(q, p))) <= R(2) * unit, what + ": symmetric");
            form += R(static_cast<int>(p % 3) - 1) * action(p, q) * R(static_cast<int>(q % 3) - 1);
        }
    check(n < 2 || form > R(0), what + ": positive");
}

// Q diag(levels) Q^T with Q made of the rotations with 3/5 and 4/5, or Q = 1.
template <RealScalar R> Matrix<R> operator_with(const std::vector<R>& levels, bool turned) {
    const Index n = std::ssize(levels);
    Matrix<R> q(n, n);
    for (Index p = 0; p < n; ++p)
        q(p, p) = R(1);
    const R cs = fraction<R>(3, 5), sn = fraction<R>(4, 5);
    for (Index p = 0; turned && p + 1 < n; ++p)
        for (Index r = 0; r < n; ++r) {
            const R a = q(r, p), b = q(r, p + 1);
            q(r, p) = cs * a + sn * b;
            q(r, p + 1) = cs * b - sn * a;
        }
    Matrix<R> out(n, n);
    for (Index c = 0; c < n; ++c)
        for (Index r = 0; r < n; ++r)
            for (Index k = 0; k < n; ++k)
                out(r, c) += q(r, k) * levels[at(k)] * q(c, k);
    return out;
}

template <RealScalar R> void preconditioner() {
    const R tenth = R(1) / R(10);
    struct Levels {
        const char* what;
        std::vector<R> upper, lower;
    };
    const R close = fraction<R>(1, 64);
    const std::vector<Levels> all{
        {"both sides of the floor", {R(1), R(1) + close, R(3)}, {R(0), R(1) - close}},
        {"equal levels", {R(1), R(1), R(2)}, {R(1), R(1)}},
        {"levels in the wrong order", {R(-2), fraction<R>(1, 2)}, {R(1), R(3), fraction<R>(9, 16)}},
        {"one of each", {R(2)}, {R(-1)}}};
    for (const Levels& levels : all)
        for (const bool turned : {false, true})
            for (const R& floor : {tenth, R(1)}) {
                const Matrix<R> upper = operator_with<R>(levels.upper, turned),
                                lower = operator_with<R>(levels.lower, turned);
                const PairPreconditioner<R> m(upper.clone(), lower.clone(), floor);
                const Index u = upper.rows(), l = lower.rows();
                same_action<R>(
                    upper, lower, floor,
                    [&](auto v, auto image) {
                        m.apply(linalg::ConstMatrixView<R>(v.data(), u, l, u),
                                linalg::MatrixView<R>(image.data(), u, l, u));
                    },
                    levels.what);
            }
    // In the equation: each kind has the operator that acts in the commutator. Every class belongs
    // to two kinds, and their operators do not commute there.
    Input<R> x = open_hand<R>(2, 2, 3, {std::vector<R>(7), std::vector<R>(7)});
    for (Index p = 0; p < 7; ++p)
        for (Index q = 0; q <= p; ++q) {
            fock<R>(x, 0, p, q,
                    p == q ? fraction<R>(static_cast<int>(p), 2)
                           : fraction<R>(static_cast<int>((3 * p + 5 * q + 1) % 7) - 3, 8));
            fock<R>(x, 1, p, q,
                    p == q ? fraction<R>(static_cast<int>(3 * p), 4)
                           : fraction<R>(static_cast<int>((2 * p + 3 * q + 2) % 5) - 2, 8));
        }
    const auto orbitals = x.orbitals();
    const auto densities = x.densities();
    const auto problem = x.problem();
    const auto part = [&](Index from, Index count, bool alpha, bool beta) {
        Matrix<R> h(count, count);
        for (Index q = 0; q < count; ++q)
            for (Index p = 0; p < count; ++p)
                h(p, q) = (alpha ? x.spins[0].fock_ao(from + p, from + q) : R(0)) +
                          (beta ? x.spins[1].fock_ao(from + p, from + q) : R(0));
        return h;
    };
    for (const auto& [from, count] : {std::pair<Index, Index>{0, 2}, {2, 2}, {4, 3}}) {
        const Matrix<R> a = part(from, count, true, false), b = part(from, count, false, true);
        R off(0);
        for (Index r = 0; r < count; ++r)
            off += a(0, r) * b(r, 1) - b(0, r) * a(r, 1);
        check(math::abs(off) > fraction<R>(1, 128), "operators that commute test nothing");
    }
    for (const R& floor : {tenth, R(2)}) {
        const Equation<R> equation(orbitals, densities, problem, false, floor);
        check(equation.size() == 16, "unknowns of the three kinds");
        const auto slice = [&](Index first, Index size) {
            return [&, first, size](linalg::ConstVectorView<R> v, linalg::VectorView<R> image) {
                Vector<R> all_of(16), result(16);
                for (Index i = 0; i < size; ++i)
                    all_of(first + i) = v(i);
                equation.precondition(all_of, result);
                for (Index i = 0; i < 16; ++i)
                    if (i >= first && i < first + size)
                        image(i - first) = result(i);
                    else
                        check(result(i) == R(0), "the preconditioner mixes two kinds");
            };
        };
        same_action<R>(part(4, 3, true, true), part(0, 2, true, true), floor, slice(0, 6),
                       "closed-virtual");
        same_action<R>(part(4, 3, true, false), part(2, 2, true, false), floor, slice(6, 6),
                       "open-virtual");
        same_action<R>(part(2, 2, false, true), part(0, 2, false, true), floor, slice(12, 4),
                       "closed-open");
    }
    // The run uses it: without integrals A is the matrix of the gaps, and one step is enough.
    Input<R> gaps = open_hand<R>(
        1, 2, 2, {std::vector<R>{R(0), R(1), R(2), R(5), R(9)}, {R(0), R(3), R(7), R(8), R(12)}});
    for (Index a = 1; a < 5; ++a) {
        gaps.spins[1].theta(0, a) = R(2);
        for (Index i = 0; i < 3 && a > 2; ++i)
            gaps.spins[0].theta(i, a) = R(4);
    }
    check(gaps.run().response.iterations == 1, "preconditioner of the run");
}

// ---- gates --------------------------------------------------------------------------------------
template <RealScalar R> void gates() {
    const std::string core = "Orbital response: inconsistent gap between frozen and active levels";
    for (const std::size_t set : {0U, 1U})
        for (const Index frozen : {0, 1})
            for (const Index active : {2, 3}) {
                const std::vector<R> levels{R(0), R(0), R(4), R(4), R(5)};
                Input<R> x = open_hand<R>(4, 0, 1, {levels, levels});
                freeze<R>(x, 0, 2);
                freeze<R>(x, 1, 2);
                x.gap = R(2);
                x.run();
                // Gap 2 of one pair of one spin: not above the gate, though the divisor 4 is.
                x.spins[set].levels(frozen) = R(1);
                x.spins[set].levels(active) = R(3);
                reject([&] { x.run(); }, core, internal_error);
                x.gap = math::adjacent(R(2), false);
                x.run();
                // The frozen level far above the active one: large in magnitude, but negative.
                x.spins[set].levels(frozen) = R(100);
                reject([&] { x.run(); }, core, internal_error);
            }
}

// ---- both ends of the range ---------------------------------------------------------------------
template <RealScalar R> void range() {
    const R top = scalar_traits<R>::largest(), part = R(3) * (top / R(8)); // 3/8 of the range
    const auto refused = [](const Input<R>& x, const std::string& what) {
        try {
            x.run();
        } catch (const Error& e) {
            check(e.kind() == numerical_failure && e.location().empty() &&
                      std::string(e.what()) == "Orbital response: nonfinite " + what,
                  "wanted: " + what + "; found: " + e.what());
            return;
        }
        check(false, "not refused: " + what);
    };
    const std::string common = "Fock matrix over the common orbitals",
                      gap = "gap between occupied and virtual levels",
                      twice = "double gap between frozen and active levels";
    const auto hand_pair = [](const Kind& kind, const std::array<R, 2>& alpha,
                              const std::array<R, 2>& beta) {
        return open_hand<R>(kind.closed, kind.open, kind.virtuals,
                            {std::vector<R>{alpha[0], alpha[1]}, {beta[0], beta[1]}});
    };
    // An element of C^T F C beyond the range, in either spin and in any place, also with y = 0 and
    // where the projection replaces it.
    for (const Kind& kind : kinds)
        for (const std::size_t s : {0U, 1U})
            for (const auto& [p, q] : {std::pair<Index, Index>{0, 0}, {1, 0}, {1, 1}}) {
                Input<R> x = hand_pair(kind, {R(0), R(1)}, {R(0), R(1)});
                for (Index r = 0; r < 2; ++r)
                    x.common.c(r, r) = R(2);
                x.spins[s].fock_ao(p, q) = x.spins[s].fock_ao(q, p) = R(2) * part;
                refused(x, common);
            }
    // Finite elements whose sum, the condition, or whose difference, in f^, is not finite. Halved
    // first it would be; that is refused as every overflow.
    for (const R& sign : {R(1), R(-1)}) {
        Input<R> x = hand_pair(kinds[0], {R(0), R(1)}, {R(0), R(1)});
        fock<R>(x, 0, 1, 0, R(R(2) * part));
        fock<R>(x, 1, 1, 0, R(sign * (R(2) * part)));
        refused(x, common);
    }
    // The equation alone: its results have twice these elements.
    const auto accepted = [](const Input<R>& x) {
        const auto orbitals = x.orbitals();
        const auto densities = x.densities();
        const auto problem = x.problem();
        return R(Equation<R>(orbitals, densities, problem, false).common()->conditions()(0));
    };
    // For the other kinds nothing is added: the element of the other spin does not count.
    for (const std::size_t kind : {1U, 2U}) {
        Input<R> x = hand_pair(kinds[kind], {R(0), R(1)}, {R(0), R(1)});
        fock<R>(x, 0, 1, 0, R(R(2) * part));
        fock<R>(x, 1, 1, 0, R(-(R(2) * part)));
        check(accepted(x) == (kind == 1 ? R(2) * part : R(-(R(2) * part))), "a condition");
    }
    // Differences of levels that the preconditioner divides by, with y = 0 and with levels in the
    // wrong order; for closed-virtual already the sum of the operators.
    for (const Kind& kind : kinds)
        for (const bool reversed : {false, true}) {
            const std::array<R, 2> wide{R(-(R(2) * part)), R(R(2) * part)},
                order = reversed ? std::array<R, 2>{wide[1], wide[0]} : wide, none{R(0), R(0)};
            refused(hand_pair(kind, kind.spins[0] ? order : none, kind.spins[1] ? order : none),
                    gap);
        }
    refused(hand_pair(kinds[0], {R(-part), part}, {R(-part), part}), gap); // each spin 3/4
    refused(hand_pair(kinds[0], {R(0), R(R(2) * part)}, {R(0), R(R(2) * part)}), gap);
    refused(hand_pair(kinds[0], {R(2) * part, R(0)}, {R(2) * part, R(0)}), gap);
    // One of several differences alone, each time between another pair of levels.
    for (const Kind& kind : kinds)
        for (const bool upper : {true, false}) {
            // Two orbitals in the class that has the far level, one in the other.
            const Index extra = upper ? (kind.virtuals ? 2 : 1) : (kind.closed ? 0 : 1);
            const std::array<Index, 3> sizes{kind.closed + (extra == 0), kind.open + (extra == 1),
                                             kind.virtuals + (extra == 2)};
            std::vector<R> levels(3), none(3);
            for (std::size_t p = 0; p < 3; ++p)
                none[p] = R(static_cast<int>(p));
            // Lower levels -3/4 and 0 with upper 0, or lower -3/8 with upper 0 and 3/4.
            levels = upper ? std::vector<R>{R(-part), R(0), R(R(2) * part)}
                           : std::vector<R>{R(-(R(2) * part)), R(0), part};
            const bool both = kind.spins[0] && kind.spins[1];
            if (both) // the operator is a sum
                for (R& level : levels)
                    level /= R(2);
            const Input<R> x =
                open_hand<R>(sizes[0], sizes[1], sizes[2],
                             {kind.spins[0] ? levels : none, kind.spins[1] ? levels : none});
            refused(x, gap);
        }
    // The levels of a spin that no pair divides by may be as far apart as they like.
    for (const std::size_t kind : {1U, 2U}) {
        const Kind& k = kinds[kind];
        const std::array<R, 2> wide{R(-(R(2) * part)), R(R(2) * part)}, one{R(0), R(1)};
        accepted(hand_pair(k, k.spins[0] ? one : wide, k.spins[1] ? one : wide));
    }
    // Finite elements with an eigenvalue beyond the range, 3/2 of it: the eigensolver refuses it.
    for (const Kind& kind : kinds) {
        const bool particles = kind.virtuals > 0;
        Input<R> x = open_hand<R>(kind.closed, kind.open + (particles ? 0 : 1), particles ? 2 : 0,
                                  {std::vector<R>(3), std::vector<R>(3)});
        for (std::size_t s = 0; s < 2; ++s)
            for (const auto& [p, q] : {std::pair<Index, Index>{1, 1}, {2, 1}, {2, 2}})
                if (kind.spins[s])
                    fock<R>(x, s, p, q, R(kind.spins[0] && kind.spins[1] ? part : R(2) * part));
        reject([&] { accepted(x); }, "symmetric_eigen", numerical_failure);
    }
    // Nor do the differences of the levels of one spin count, which RHF and UHF divide by.
    {
        Input<R> x = hand_pair(kinds[0], {R(0), R(1)}, {R(0), R(1)});
        x.spins[1].levels(0) = -(R(2) * part);
        x.spins[1].levels(1) = R(2) * part;
        check(x.run().measured.level_defect == R(2) * part, "the levels of a spin");
    }
    // Below the limit a pair is solved: z = y / gap.
    for (const Kind& kind : kinds) {
        const R high = top / R(kind.spins[0] && kind.spins[1] ? 4 : 2);
        Input<R> x = hand_pair(kind, {R(0), high}, {R(0), high});
        for (std::size_t s = 0; s < 2; ++s)
            if (kind.spins[s])
                x.spins[s].theta(0, 1) = high / R(2);
        const RelaxedDensities<R> y = x.run();
        check(near(y.relaxed[kind.spins[0] ? 0 : 1](1, 0), fraction<R>(1, 4)),
              std::string(kind.name) + ": a large gap");
    }
    // The core: both spins, with one closed active and one closed frozen orbital, no pairs.
    const auto two = [&](std::size_t set, const R& low, const R& high) {
        const std::vector<R> own{low, high}, other{R(0), R(1)};
        Input<R> x = open_hand<R>(2, 0, 0,
                                  set == 0 ? std::array<std::vector<R>, 2>{own, other}
                                           : std::array<std::vector<R>, 2>{other, own});
        freeze<R>(x, set, 1);
        return x;
    };
    const R smallest = scalar_traits<R>::smallest_normal(), e = scalar_traits<R>::epsilon();
    const bool subnormal = scalar_traits<R>::name != "mpfr";
    const std::string lost = "Orbital response: a multiplier between frozen and active orbitals is "
                             "below the range of the scalar type";
    for (const std::size_t set : {0U, 1U}) {
        Input<R> x = two(set, R(-part), part);
        x.spins[set].theta(0, 1) = top / R(8);
        refused(x, twice);
        x = two(set, R(-(R(2) * part)), R(R(2) * part));
        refused(x, twice);
        x = two(set, R(-(top / R(4))), R(top / R(4)));
        x.spins[set].theta(0, 1) = top / R(8);
        const RelaxedDensities<R> y = x.run();
        check(y.relaxed[set](0, 1) == R(1) / R(8) && y.energy_weighted(0, 1) == top / R(32) &&
                  y.measured.asymmetry_defect == R(0),
              "the largest divisor");
        // The lower end, on both sides of the smallest number.
        const R edge = smallest * (top / R(2));
        for (const R& sign : {R(1), R(-1)})
            for (const R& theta :
                 {R(R(1) / R(16)), math::adjacent(edge, false), edge, R(R(1) / R(4))}) {
                x = two(set, R(0), R(top / R(4)));
                x.spins[set].theta(0, 1) = sign * theta;
                if (!subnormal && theta < edge) {
                    reject([&] { x.run(); }, lost, numerical_failure);
                    continue;
                }
                const RelaxedDensities<R> z = x.run();
                check(z.relaxed[set](0, 1) == sign * theta / (top / R(2)) &&
                          math::abs(R(z.energy_weighted_correlation(0, 1) - sign * theta / R(2))) <=
                              e,
                      "a multiplier at the lower end");
            }
    }
    // The same quotient made of the singles alone, 2 f_ma t / (2 gap), or of two terms that leave
    // a small rest. Theta is zero or far above the limit, so that Theta alone tells nothing.
    for (const std::size_t set : {0U, 1U})
        for (const bool rest : {false, true}) {
            const std::vector<R> own{R(0), R(top / R(4)), R(top / R(4))}, other{R(0), R(1), R(2)};
            Input<R> x = open_hand<R>(2, 0, 1,
                                      set == 0 ? std::array<std::vector<R>, 2>{own, other}
                                               : std::array<std::vector<R>, 2>{other, own});
            freeze<R>(x, set, 1);
            auto& s = x.spins[set];
            // 2 f_ma t is 1/16, or 1 + 1/16 against Theta = -1.
            const R t = R(1) / R(4), f = rest ? R(R(17) / R(8)) : R(R(1) / R(8));
            s.fock(0, 2) = s.fock(2, 0) = f;
            s.correction(1, 2) = s.correction(2, 1) = t;
            s.theta(0, 1) = rest ? R(-1) : R(0);
            const auto orbitals = x.orbitals();
            const auto densities = x.densities();
            const auto problem = x.problem();
            const auto make = [&] {
                return Equation<R>(orbitals, densities, problem, false).fixed_part()[set](0, 1);
            };
            if (subnormal)
                check(make() == (R(1) / R(16)) / (top / R(2)), "a small multiplier of the singles");
            else
                reject([&] { make(); }, lost, numerical_failure);
        }
    // Order inside step (5): the double gap of beta before the common Fock matrix of alpha, that
    // before the gaps of the pairs, and these before a lost multiplier.
    {
        const std::vector<R> plain{R(0), R(1), R(2)};
        Input<R> x = open_hand<R>(2, 0, 1, {plain, {R(-part), part, R(2) * part}});
        freeze<R>(x, 1, 1);
        x.common.c(2, 2) = R(2);
        x.spins[0].fock_ao(2, 2) = R(2) * part;
        refused(x, twice);
        x.spins[1].levels(0) = R(0);
        refused(x, common);
        x.common.c(2, 2) = R(1);
        fock<R>(x, 1, 2, 2, R(R(2) * part));
        refused(x, gap);
        Input<R> y =
            open_hand<R>(2, 0, 1, {std::vector<R>{R(0), R(top / R(4)), R(2) * part}, plain});
        freeze<R>(y, 0, 1);
        y.spins[0].theta(0, 1) = R(1) / R(16);
        fock<R>(y, 0, 0, 0, R(-(R(2) * part)));
        refused(y, gap);
    }
    // A pair whose multiplier is lost is seen by the residual, which is that of the result.
    for (const std::size_t kind : {1U, 2U}) {
        const Kind& k = kinds[kind];
        Input<R> x = hand_pair(k, {R(0), R(top / R(4))}, {R(0), R(top / R(4))});
        const std::size_t s = k.spins[0] ? 0 : 1;
        x.spins[s].theta(0, 1) = R(1) / R(16);
        if (subnormal)
            check(math::abs(R(x.run().energy_weighted_correlation(0, 1) - R(1) / R(32))) <= e,
                  "a small multiplier of a pair");
        else
            reject([&] { x.run(); }, "did not reach the threshold", numerical_failure);
    }
    // Finite numbers whose sums leave the range in a result.
    for (const Kind& kind : kinds) {
        Input<R> x = pair<R>(kind, fraction<R>(1, 4)); // z = 4
        for (std::size_t s = 0; s < 2; ++s)
            if (kind.spins[s])
                x.spins[s].fock_ao(1, 0) = x.spins[s].fock_ao(0, 1) = top / R(4);
        x.common.c(0, 0) = x.common.c(1, 1) = R(1);
        try {
            x.run();
            check(false, std::string(kind.name) + ": a sum beyond the range is accepted");
        } catch (const Error& error) {
            // X, which has F, or the correction; none of both is returned.
            check(error.kind() == numerical_failure &&
                      std::string_view(error.what()).starts_with("Orbital response: nonfinite "),
                  error.what());
        }
    }
    // The correction alone: two pairs with z = 1 and 2 z g = 7/8 of the range each. An element of X
    // has one pair and one spin, 7/16.
    {
        const std::vector<R> levels{R(0), R(0), fraction<R>(1, 2), fraction<R>(1, 2)};
        Input<R> y = open_hand<R>(2, 0, 2, {levels, levels});
        for (auto& s : y.spins)
            for (const Index i : {0, 1}) {
                s.fock_ao(i + 2, i) = s.fock_ao(i, i + 2) = R(7) * (top / R(32));
                s.theta(i, i + 2) = R(1);
            }
        refused(y, "energy correction");
    }
    // The measured values, each alone.
    {
        const std::vector<R> plain{R(0), R(1)};
        Input<R> x = open_hand<R>(2, 0, 0, {plain, plain});
        x.spins[1].fock(0, 0) = top;
        x.spins[1].levels(0) = -top;
        refused(x, "difference of Fock matrix and levels");
        for (const std::size_t s : {0U, 1U}) {
            // Each spin finite; the sum of X - X^T over the spins is not.
            x = open_hand<R>(2, 0, 0, {plain, plain});
            for (auto& spin : x.spins) {
                spin.theta(0, 1) = part;
                spin.theta(1, 0) = -part;
            }
            refused(x, "asymmetry of the generalized matrix");
            // X is zero for a sum over the spins, 2 [f - epsilon, D'] of one spin is not finite.
            x = open_hand<R>(2, 0, 0, {plain, plain});
            x.spins[s].fock(0, 1) = x.spins[s].fock(1, 0) = top / R(2);
            x.spins[s].correction(0, 0) = R(4);
            refused(x, "defect of RSP-EQ-118");
        }
        // Theta + 2 f D' of one spin alone: X has the matrix over the functions, which is zero, and
        // the defect the difference from the levels, which is zero too.
        for (const std::size_t s : {0U, 1U}) {
            x = open_hand<R>(2, 0, 1, {std::vector<R>{R(0), R(1), R(2)}, {R(0), R(1), R(2)}});
            x.spins[s].fock(2, 0) = x.spins[s].fock(0, 2) = top / R(4);
            x.spins[s].correction(1, 2) = x.spins[s].correction(2, 1) = R(4);
            const auto orbitals = x.orbitals();
            const auto densities = x.densities();
            const auto problem = x.problem();
            reject(
                [&] {
                    const Equation<R> equation(orbitals, densities, problem, false);
                    Vector<R> z(2);
                    equation.relax(z, Vector<R>(2), false);
                },
                "Orbital response: nonfinite asymmetry inside the spaces of a spin",
                numerical_failure);
        }
    }
    // Elements between species, with the labels and the coefficients of the common orbitals.
    symmetry::Adaptation<R> adapted;
    adapted.blocks = {{"a", 1, 1, 0, false}, {"b", 1, 1, 1, false}};
    const auto species = [&](std::size_t set, auto&& change, const std::string& what) {
        const std::vector<R> plain{R(0), R(1)};
        Input<R> x = open_hand<R>(2, 0, 0, {plain, plain});
        x.overlap(0, 1) = x.overlap(1, 0) = R(16);
        x.common.labels = {{0, 0, 0}, {1, 0, 0}};
        for (auto& s : x.spins) {
            s.labels = x.common.labels;
            s.fock_ao = Matrix<R>(2, 2);
        }
        change(x.spins[set]);
        reject(
            [&] {
                relaxed_densities<R>(x.orbitals(), x.densities(), x.problem(), x.reduction,
                                     &adapted, x.options);
            },
            "Orbital response: nonfinite " + what, numerical_failure);
    };
    for (const std::size_t set : {0U, 1U}) {
        species(
            set, [&](auto& s) { s.correction(0, 0) = s.correction(1, 1) = part; },
            "relaxed density between species");
        species(
            set, [&](auto& s) { s.theta(0, 0) = s.theta(1, 1) = part; },
            "energy-weighted density between species");
    }
}

// The reported elements between species belong to the common orbitals and their labels: here those
// of the spins are named the other way round, which must not matter.
template <RealScalar R> void species_of_common() {
    symmetry::Adaptation<R> adapted;
    adapted.blocks = {{"a", 1, 2, 0, false}, {"b", 1, 1, 2, false}};
    const std::vector<R> plain{R(0), R(1), R(2)};
    for (const std::size_t set : {0U, 1U}) {
        Input<R> x = open_hand<R>(3, 0, 0, {plain, plain});
        x.common.labels = {{0, 0, 0}, {0, 1, 0}, {1, 0, 0}};
        for (auto& s : x.spins)
            s.labels = {{1, 0, 0}, {0, 0, 0}, {0, 1, 0}};
        x.spins[set].correction(0, 1) = x.spins[set].correction(1, 0) = R(5);
        x.spins[set].correction(1, 2) = x.spins[set].correction(2, 1) = R(3);
        const RelaxedDensities<R> y = relaxed_densities<R>(x.orbitals(), x.densities(), x.problem(),
                                                           x.reduction, &adapted, x.options);
        check(y.measured.species_relaxed == R(3),
              "elements between species of the common orbitals");
        // Omega_12 = (f D + D f)_12 / 2 = (1 + 2) 3 / 2, with F = diag(0, 1, 2).
        check(y.measured.species_energy_weighted == R(9) / R(2), "Omega between species");
    }
}

template <RealScalar R> void all(const JsonValue& file) {
    forms<R>(file);
    labels<R>();
    single_pairs<R>();
    core<R>();
    unsymmetric_fock<R>();
    levels_that_differ<R>();
    small_half_difference<R>();
    small_dropped_row<R>();
    small_terms<R>();
    preconditioner<R>();
    gates<R>();
    species_of_common<R>();
    range<R>();
}
} // namespace

// Usage: test_rohf_limits ROHF_FIXTURE binary|256|512
int main(int argc, char** argv) {
    try {
        check(argc == 3, "wrong arguments");
        const std::string_view type = argv[2];
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue file = io::read_json_file(argv[1]);
        if (type == "binary") {
            all<Binary32>(file);
            all<Binary64>(file);
#if defined(MAHOQC_ENABLE_BINARY128)
            all<Binary128>(file);
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        all<MultiPrecision>(file);
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

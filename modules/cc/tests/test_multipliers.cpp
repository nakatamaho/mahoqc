// The CCSD multipliers: docs/verification/cc-gradients.md, "Part B". The residual eta and
// the solution against the exact fixture for CCSD and, with the source of the fixture, for
// CCSD(T); the transpose of the Jacobian against the residual of the amplitudes; the closed
// shell against the spin blocks; the solver and its refusals.
#include "multiplier_definition.hpp"
#include "multiplier_fixture.hpp"
#include "solver_model.hpp"

#include "mahoqc/cc/multipliers.hpp"
#include "mahoqc/cc/residual.hpp"

#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::element, cc::detail::Position;

const std::array<const char*, 2> models{"ccsd", "ccsd(t)"};

// 64 n e: the factor of the rounding budget.
template <RealScalar R> R unit(Index functions) {
    return R(64) * math::from_integer<R>(functions) * scalar_traits<R>::epsilon();
}

template <RealScalar R> struct Setting {
    Problem<R> problem;
    AoBackend<R> backend;
    ReferenceSpace<R> blocks;

    explicit Setting(Problem<R> p)
        : problem(std::move(p)), backend(problem.h.view(), problem.eri()),
          blocks(problem.space(backend)) {}
    Setting(const Setting&) = delete;
};

// Largest |x| / (budget of its element), the budget with the magnitudes of both sides.
template <RealScalar R>
R share(const Amplitudes<R>& x, const Problem<R>& p, const Amplitudes<R>& lambda,
        const Amplitudes<R>* source, const R& factor) {
    const SpinOrbitalMultipliers scale(p, lambda, true);
    const auto &frozen = p.orbitals.frozen, &occupied = p.orbitals.occupied;
    R most(0);
    const auto look = [&](const R& value, Real64 magnitude, const R* added) {
        if (added != nullptr) {
            magnitude += math::abs(math::convert<Real64>(*added));
        }
        check(magnitude > 0 || value == R(0), "a number without a scale");
        if (magnitude > 0) {
            most = math::max(most, R(math::abs(value) / (factor * math::convert<R>(magnitude))));
        }
    };
    for (std::size_t s = 0; s < 2; ++s) {
        const Spin a = spin_of(Index(s));
        const auto [o, v] = x.counts(a);
        for (Index k = 0; k < o * v; ++k) {
            look(x.singles(a).data()[k],
                 scale.eta(scale.place(s, frozen[s] + k / v), scale.place(s, occupied[s] + k % v)),
                 source == nullptr ? nullptr : source->singles(a).data() + k);
        }
        for (std::size_t u = s; u < 2; ++u) {
            const Spin b = spin_of(Index(u));
            const auto [ou, vu] = x.counts(b);
            const auto& d = x.doubles(a, b);
            for (Index k = 0; k < d.size(); ++k) {
                const Index i = k / (v * vu) % o, j = k / (v * vu * o);
                const R* const added =
                    source == nullptr ? nullptr : source->doubles(a, b).data() + k;
                look(d.data()[k],
                     scale.eta(scale.place(s, frozen[s] + i), scale.place(u, frozen[u] + j),
                               scale.place(s, occupied[s] + k % v),
                               scale.place(u, occupied[u] + k / v % vu)),
                     added);
            }
        }
    }
    return most;
}

template <RealScalar R> std::string shown(const R& x) {
    std::ostringstream out;
    out.precision(2);
    out << math::convert<Real64>(x);
    return out.str();
}

// lambda of the fixture: eta is zero, and the solver finds it again.
template <RealScalar R> void fixture(const std::vector<GradientCase>& cases) {
    for (const GradientCase& c : cases) {
        const Setting<R> s(problem_of<R>(c));
        const Amplitudes<R>& t = s.problem.t;
        const auto source = amplitudes_of<R>(c, "source1", "source2");
        for (const std::string model : models) {
            const bool triples = model == "ccsd(t)";
            const std::string one = "lambda1 " + model, two = "lambda2 " + model;
            const auto lambda = amplitudes_of<R>(c, one, two);
            const Amplitudes<R>* const added = triples ? &source : nullptr;
            const std::string what = c.name + ' ' + model;
            const R factor = unit<R>(c.functions);
            const auto eta = multiplier_residual(s.blocks, s.backend, t, lambda, added);
            const R part = share(eta, s.problem, lambda, added, factor);
            check(part <= R(1), what + ": eta, share of the limit " + shown(part));

            const SpinOrbitalMultipliers scale(s.problem, lambda, true);
            Real64 largest = scale.largest_eta();
            if (triples) {
                compare(source, source, [&](const char*, const R& x, const R&) {
                    largest = std::max(largest, math::abs(math::convert<Real64>(x)));
                });
            }
            R gap = scalar_traits<R>::largest();
            const cc::detail::SpinBlocks<R> form(s.blocks);
            form.for_each_denominator(
                [&](const Position&, const R& d) { gap = math::min(gap, R(-d)); });
            MultiplierOptions<R> options;
            // Software arithmetic: a third of the evaluations that the default would need.
            options.residual = math::max(default_residual<R>(c.functions), power_of_two<R>(-60));
            const R limit = R(100) * (options.residual + factor * math::convert<R>(largest)) / gap;
            R size(0); // of lambda; a limit above a tenth of it is no evidence
            compare(lambda, lambda, [&](const char*, const R& x, const R&) {
                size = math::max(size, R(math::abs(x)));
            });
            // In 256 bits the closed shell is solved in its own form alone, for the time.
            if (!c.closed_shell || scalar_traits<R>::precision() <= 113) {
                const auto solved = solve_multipliers(s.blocks, s.backend, t, added, options, 0);
                const R off = largest_difference(solved.lambda, lambda);
                check(off <= limit, what + ": lambda, off by " + shown(off));
                std::cout << scalar_traits<R>::name << ' ' << what << ": eta " << shown(part)
                          << " of its limit; lambda off by " << shown(off) << ", limit "
                          << shown(limit) << (limit > size / R(10) ? " (weak), " : ", ")
                          << solved.history.size() << " evaluations\n";
            }
            if (!c.closed_shell) {
                continue;
            }
            const auto space = reduced(s.blocks);
            const auto half = reduced(t), from = reduced(source);
            const auto closed = multiplier_residual(space, s.backend, half, reduced(lambda),
                                                    triples ? &from : nullptr);
            const R share_closed = share(expanded(closed), s.problem, lambda, added, factor);
            check(share_closed <= R(1), what + ": eta, closed shell " + shown(share_closed));
            const auto again =
                solve_multipliers(space, s.backend, half, triples ? &from : nullptr, options, 0);
            const R apart = largest_difference(expanded(again.lambda), lambda);
            check(again.lambda.closed_shell() && apart <= limit,
                  what + ": lambda, closed shell, off by " + shown(apart));
            if (triples && scalar_traits<R>::precision() == 53) {
                // The source summed over the spins, CCG-EQ-055, must not pass. The limit of
                // binary32 is larger than its effect.
                Amplitudes<R> sum(t.counts(alpha));
                const auto& a = c.spaces[0];
                for (const auto& [k, x] : c.elements("closed-source1")) {
                    sum.singles(alpha)(k[1] - a.occupied, k[0] - a.frozen) = parse_decimal<R>(x);
                }
                for (const auto& [k, x] : c.elements("closed-source2")) {
                    sum.doubles(alpha, beta)(k[2] - a.occupied, k[3] - a.occupied, k[0] - a.frozen,
                                             k[1] - a.frozen) = parse_decimal<R>(x);
                }
                const auto wrong = solve_multipliers(space, s.backend, half, &sum, options, 0);
                check(largest_difference(expanded(wrong.lambda), lambda) > R(10) * limit,
                      what + ": the spin sum of the source is not seen");
            }
        }
    }
}

// <lambda, J r> + dE(r) = <eta, r>. The Lagrangian is a polynomial of degree four in the
// amplitudes, so that the five-point formula with step one is exact, and for integers so is
// the arithmetic of 53 bits and more.
template <RealScalar R> void transpose_of_the_jacobian(bool closed) {
    const Setting<R> s(closed ? closed_problem<R>(5, {2, 2}, 1, 61)
                              : integer_problem<R>(5, {{{2, 2}, {1, 3}}}, {1, 1}, 62));
    const auto& p = s.problem;
    const auto space = closed ? reduced(s.blocks) : s.problem.space(s.backend);
    const auto a = p.t.counts(alpha), b = p.t.counts(beta);
    const auto draw = [&](std::uint32_t seed) {
        return closed ? random_closed<R>(a, seed) : random_amplitudes<R>(a, b, seed);
    };
    const auto t = draw(64), lambda = draw(65), r = draw(66);
    const auto product = [&](const Amplitudes<R>& x, const Amplitudes<R>& y) {
        const auto of = [](const Amplitudes<R>& z) {
            return [&z](const Position& q) { return element(z, q); };
        };
        return closed ? cc::detail::ClosedShell<R>(space).product(of(x), of(y))
                      : cc::detail::SpinBlocks<R>(space).product(of(x), of(y));
    };
    const auto lagrangian = [&](int step) -> R {
        auto moved = draw(64);
        for (const Spin z : {alpha, beta}) {
            if (closed && z == beta) {
                break;
            }
            for (Index k = 0; k < t.singles(z).rows() * t.singles(z).columns(); ++k) {
                moved.singles(z).data()[k] += R(step) * r.singles(z).data()[k];
            }
        }
        for (const auto& [x, y] :
             {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
            if (closed && x == y) {
                continue;
            }
            for (Index k = 0; k < t.doubles(x, y).size(); ++k) {
                moved.doubles(x, y).data()[k] += R(step) * r.doubles(x, y).data()[k];
            }
        }
        const auto at = residual(space, s.backend, moved);
        return at.energy.total() + product(lambda, at.omega);
    };
    const R twelve = R(8) * (lagrangian(1) - lagrangian(-1)) - (lagrangian(2) - lagrangian(-2));
    const auto eta = multiplier_residual(space, s.backend, t, lambda, nullptr);
    const R wanted = R(12) * product(eta, r);
    check(twelve != R(0) && twelve == wanted, std::string("transpose of the Jacobian, ") +
                                                  (closed ? "closed shell" : "spin blocks") + ": " +
                                                  shown(twelve) + " and " + shown(wanted));
}

// The definition over spin orbitals is that of the equations: its eta vanishes for the
// fixture, away from its solution it is that of the library, and so is the closed shell.
void definition(const std::vector<GradientCase>& cases) {
    using R = Real64;
    for (const GradientCase& c : cases) {
        const auto p = problem_of<R>(c);
        const auto lambda = amplitudes_of<R>(c, "lambda1 ccsd", "lambda2 ccsd");
        const SpinOrbitalMultipliers value(p, lambda, false), scale(p, lambda, true);
        check(value.largest_eta() <= unit<R>(c.functions) * scale.largest_eta(),
              c.name + ": definition, eta " + shown(value.largest_eta()) + " of " +
                  shown(scale.largest_eta()));
    }
    // 4 holes and 5 particles, all of them random.
    auto p = closed_problem<R>(9, {4, 5}, 0, 71);
    for (Index k = 0; k < p.w.size(); ++k) {
        p.w.data()[k] /= R(3);
    }
    const Setting<R> s(std::move(p));
    const OrbitalCounts counts{4, 5};
    const auto lambda = random_closed<R>(counts, 72);
    const auto both = expanded(lambda);
    const auto t = reduced(s.problem.t);
    const auto closed = multiplier_residual(reduced(s.blocks), s.backend, t, lambda, nullptr);
    auto difference = multiplier_residual(s.blocks, s.backend, s.problem.t, both, nullptr);
    const auto seen = expanded(closed);
    const SpinOrbitalMultipliers value(s.problem, both, false);
    const Index o = 4;
    R off(0);
    const R scale = SpinOrbitalMultipliers(s.problem, both, true).largest_eta();
    for (const auto& [x, y, a, b] :
         {std::array<Index, 4>{0, 3, 1, 4}, {2, 1, 0, 0}, {3, 3, 2, 2}}) {
        const Index i = value.place(0, x), j = value.place(1, y), c = value.place(0, o + a),
                    d = value.place(1, o + b);
        off = std::max(
            off, math::abs(value.eta(i, j, c, d) - difference.doubles(alpha, beta)(a, b, x, y)));
        off = std::max(off, math::abs(value.eta(i, c) - difference.singles(alpha)(a, x)));
    }
    check(off <= unit<R>(9) * scale, "definition, larger model: off by " + shown(off));
    for (const Spin z : {alpha, beta}) {
        for (Index k = 0; k < 20; ++k) {
            difference.singles(z).data()[k] -= seen.singles(z).data()[k];
        }
    }
    for (const auto& [x, y] :
         {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
        for (Index k = 0; k < seen.doubles(x, y).size(); ++k) {
            difference.doubles(x, y).data()[k] -= seen.doubles(x, y).data()[k];
        }
    }
    const R part = share<R>(difference, s.problem, both, nullptr, R(2 * unit<R>(9)));
    check(part <= 1, "closed shell and spin blocks, larger model: " + shown(part));
    std::cout << "4 holes, 5 particles: both forms differ by " << shown(part) << " of the limit\n";
}

// The requests of the design, and eta with its symmetry exactly.
void requests() {
    using R = Real64;
    const auto p = closed_problem<R>(5, {2, 3}, 0, 81);
    const DenseBackend<R> dense(p.h.view(), p.w);
    auto blocks = p.space(dense);
    for (auto& c : blocks.spins) { // the integers give no levels that the solver takes
        for (Index q = 0; q < c.energies.size(); ++q) {
            c.energies(q) = R(q < 2 ? -1 : 1);
        }
    }
    const auto closed = reduced(blocks);
    MultiplierOptions<R> options;
    options.residual = scalar_traits<R>::largest(); // the first evaluation is the last
    for (const bool one : {true, false}) {
        const auto t = reduced(p.t);
        const auto before = dense.requests();
        const auto r =
            solve_multipliers(one ? closed : blocks, dense, one ? t : p.t, nullptr, options, 0);
        const auto& now = dense.requests();
        check(r.history.size() == 1 && r.history[0].iteration == 1 && r.history[0].diis_pairs == 0,
              "requests: one evaluation");
        // Before the iteration one Fock matrix, the blocks and the ladder of t.
        check(now.fock - before.fock == 1 && now.two_electron - before.two_electron == 1 &&
                  now.pair_ladder - before.pair_ladder == (one ? 1 + 1 : 3 + 3) &&
                  now.block - before.block == (one ? 6 + 1 : 22 + 4) &&
                  now.free_row - before.free_row == (one ? 2 : 8) && now.hole_slice == 0,
              "requests: numbers");
        if (one) {
            identical(expanded(r.lambda), p.t, "stop in the first evaluation, closed shell");
        } else {
            identical(r.lambda, p.t, "stop in the first evaluation");
        }
    }
    const auto eta = multiplier_residual(blocks, dense, p.t, p.t, nullptr);
    for (const Spin z : {alpha, beta}) {
        const auto& d = eta.doubles(z, z);
        each_double({2, 3}, [&](Index a, Index b, Index i, Index j) {
            check(d(a, b, i, j) == -d(b, a, i, j) && d(a, b, i, j) == -d(a, b, j, i),
                  "eta: antisymmetry");
        });
    }
    const auto t = reduced(p.t);
    const auto half = multiplier_residual(closed, dense, t, t, nullptr);
    const auto& d = half.doubles(alpha, beta);
    each_double({2, 3}, [&](Index a, Index b, Index i, Index j) {
        check(d(a, b, i, j) == d(b, a, j, i), "eta: exchange of the electrons");
    });
}

void solver() {
    using R = Real64;
    const Chain<R> chain(6, 3, 2, false);
    SolverOptions<R> amplitudes;
    amplitudes.residual = amplitudes.energy_change = parse_decimal<R>("1e-12");
    const auto t = solve(chain.space, chain.backend, amplitudes).amplitudes;
    MultiplierOptions<R> o;
    o.residual = parse_decimal<R>("1e-12");
    const auto s = solve_multipliers(chain.space, chain.backend, t, nullptr, o, 0);
    for (std::size_t m = 0; m < s.history.size(); ++m) {
        const auto& row = s.history[m];
        check(row.iteration == Index(m) + 1 &&
                  (row.residual < o.residual) == (m + 1 == s.history.size()) &&
                  row.diis_pairs <= std::min<Index>(Index(m), 8),
              "solver: rows");
    }
    // The returned lambda is the one whose residual was measured.
    const auto eta = multiplier_residual(chain.space, chain.backend, t, s.lambda, nullptr);
    const cc::detail::SpinBlocks<R> form(chain.space);
    const R norm =
        cc::detail::norm<R>(form, [&](const Position& p) -> const R& { return element(eta, p); });
    check(norm == s.history.back().residual, "solver: residual of the returned multipliers");
    // Another path to the same solution.
    auto plain = o;
    plain.diis_size = 0;
    const auto steps = solve_multipliers(chain.space, chain.backend, t, nullptr, plain, 0);
    check(steps.history.size() > s.history.size() &&
              largest_difference(steps.lambda, s.lambda) < parse_decimal<R>("1e-11"),
          "solver: plain steps");

    const auto run = [&](const ReferenceSpace<R>& space, const Amplitudes<R>& at,
                         const Amplitudes<R>* source, const MultiplierOptions<R>& with,
                         Index held) {
        return [&space, &chain, &at, source, with, held] {
            solve_multipliers(space, chain.backend, at, source, with, held);
        };
    };
    auto bad = o;
    bad.max_iterations = 2;
    fails(run(chain.space, t, nullptr, bad, 0), ErrorKind::not_converged,
          "CC multipliers did not converge after 2 evaluations: residual ");
    bad.max_iterations = 0;
    refuses(run(chain.space, t, nullptr, bad, 0), "at least one evaluation");
    bad = o;
    bad.residual = R(0);
    refuses(run(chain.space, t, nullptr, bad, 0), "threshold is not positive");
    bad = o;
    bad.diis_size = 9;
    refuses(run(chain.space, t, nullptr, bad, 0), "diis_size");
    bad = o;
    bad.memory_limit = s.planned_bytes - 1;
    fails(run(chain.space, t, nullptr, bad, 0), ErrorKind::invalid_input,
          std::to_string(s.planned_bytes) + " bytes");
    bad.memory_limit = s.planned_bytes;
    fails(run(chain.space, t, nullptr, bad, 1), ErrorKind::invalid_input,
          std::to_string(s.planned_bytes + 1) + " bytes");
    const auto small = Amplitudes<R>({3, 3}, {1, 4});
    refuses(run(chain.space, small, nullptr, o, 0), "numbers of orbitals");
    refuses(run(chain.space, t, &small, o, 0), "numbers of orbitals");
    refuses(run(chain.space, Amplitudes<R>(OrbitalCounts{3, 3}), nullptr, o, 0), "are mixed");
    Amplitudes<R> source({3, 3}, {2, 4});
    source.singles(beta)(1, 1) = math::adjacent(scalar_traits<R>::largest(), true);
    fails(run(chain.space, t, &source, o, 0), ErrorKind::numerical_failure,
          "nonfinite source of the multipliers");
    Chain<R> gap(6, 3, 2, false);
    gap.space.gap_limit = R(2);
    bad.memory_limit = 0; // refused later
    fails(run(gap.space, t, nullptr, bad, 0), ErrorKind::numerical_failure, "singles denominator");
}

// One spin or both without an excitation; a spin without electrons beside one with some.
template <RealScalar R> void empty_spaces() {
    MultiplierOptions<R> o;
    o.memory_limit = 0;
    for (const auto& [a, b] : {std::pair{OrbitalCounts{0, 4}, OrbitalCounts{4, 0}},
                               std::pair{OrbitalCounts{4, 0}, OrbitalCounts{4, 0}}}) {
        const auto p = integer_problem<R>(4, {a, b}, {0, 0}, 91);
        const DenseBackend<R> dense(p.h.view(), p.w);
        const auto space = p.space(dense);
        const auto before = dense.requests();
        const auto r = solve_multipliers(space, dense, p.t, nullptr, o, 0);
        const auto& now = dense.requests();
        check(r.history.empty() && r.planned_bytes == 0 && r.peak_bytes == 0 &&
                  now.fock == before.fock && now.block == 0 && now.free_row == 0,
              "no excitation");
    }
    const Problem<R> p = closed_problem<R>(3, {3, 0}, 0, 92);
    const DenseBackend<R> dense(p.h.view(), p.w);
    const auto space = reduced(p.space(dense));
    check(solve_multipliers(space, dense, reduced(p.t), nullptr, o, 0).history.empty(),
          "no excitation, closed shell");
    for (const auto& [a, b] : {std::pair{OrbitalCounts{2, 2}, OrbitalCounts{0, 4}},
                               std::pair{OrbitalCounts{4, 0}, OrbitalCounts{1, 3}}}) {
        const auto q = integer_problem<R>(4, {a, b}, {0, 0}, 93);
        const DenseBackend<R> other(q.h.view(), q.w);
        const auto eta = multiplier_residual(q.space(other), other, q.t, q.t, nullptr);
        const R part = share<R>(eta, q, q.t, nullptr, R(1));
        check(part <= R(1) + unit<R>(4) && part > R(0), "one spin alone");
    }
}

template <RealScalar R>
void one_type(const std::vector<GradientCase>& cases, const std::string& part = "") {
    fixture<R>(cases);
    if (!part.empty() && part != "models") {
        return;
    }
    empty_spaces<R>();
    if (scalar_traits<R>::precision() >= 53) {
        transpose_of_the_jacobian<R>(false);
        transpose_of_the_jacobian<R>(true);
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc == 3 || argc == 4,
              "usage: test_cc_multipliers FIXTURE binary32|binary64|binary128|mpfr [CASE|models]");
        auto cases = read_gradient_fixture(argv[1]);
        const std::string part = argc == 4 ? argv[3] : "";
        if (!part.empty()) {
            std::erase_if(cases, [&](const GradientCase& c) { return c.name != part; });
            check(cases.size() == (part == "models" ? 0 : 1), "no case " + part);
        }
        const std::string_view type = argv[2];
        if (type == "binary32") {
            one_type<std::type_identity_t<Binary32>>(cases);
        } else if (type == "binary64") {
            one_type<Real64>(cases);
            definition(cases);
            requests();
            solver();
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary128") {
            one_type<std::type_identity_t<Binary128>>(cases);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            one_type<std::type_identity_t<MultiPrecision>>(cases, part);
#endif
        } else {
            check(false, "unknown type");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

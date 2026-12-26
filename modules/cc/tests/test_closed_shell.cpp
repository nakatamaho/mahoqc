// The closed-shell residual and energy against the exact fixture, the definition
// over spin orbitals and the spin blocks; the closed-shell form of the solver; the
// T1 diagnostic. See docs/verification/cc.md, "Part C".
#include "closed_model.hpp"
#include "solver_model.hpp"

#include "mahoqc/cc/diagnostics.hpp"
#include "mahoqc/cc/residual.hpp"

#include <algorithm>
#include <functional>
#include <map>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::ClosedShell, cc::detail::SpinBlocks, cc::detail::Position, cc::detail::Trace;

template <typename R> R eps() { return scalar_traits<R>::epsilon(); }

template <typename Scalar>
concept HasClosedShell = requires(OrbitalCounts c) { Amplitudes<Scalar>(c); };
static_assert(HasClosedShell<Binary64> && !HasClosedShell<ComplexBinary64>);

// Equality is demanded only where no sum rounds. A model that needs more than the 24
// bits of binary32 would be left out there; none of the present ones does, and the
// two larger ones are run in binary64 only.
template <RealScalar R> bool too_short(int bits, const std::string& what) {
    if (bits <= scalar_traits<R>::precision()) {
        return false;
    }
    check(scalar_traits<R>::precision() < 53,
          what + ": sums may round, " + std::to_string(bits) + " bits");
    std::cout << "not run in binary32, " << bits << " bits: " << what << '\n';
    return true;
}

template <RealScalar R>
void same_energy(const CorrelationEnergy<R>& a, const CorrelationEnergy<R>& b,
                 const std::string& what) {
    check(a.singles == b.singles && a.same_spin == b.same_spin &&
              a.opposite_spin == b.opposite_spin,
          what + ": parts of the energy");
}

// Closed shell against the spin blocks of the same amplitudes, on two backends.
template <RealScalar R> Residual<R> both(const Problem<R>& p, const std::string& what) {
    const DenseBackend<R> dense(p.h.view(), p.w);
    const AoBackend<R> ao(p.h.view(), p.eri());
    const auto blocks = p.space(dense);
    const auto closed = reduced(blocks);
    const auto t = reduced(p.t);
    const auto wanted = residual(blocks, dense, p.t);
    const auto before = dense.requests();
    auto r = residual(closed, dense, t);
    const auto& after = dense.requests();
    const auto [o, v] = t.counts(alpha);
    const bool ladder = o * v > 0;
    check(after.fock - before.fock == 1 && after.block - before.block <= 6 &&
              after.pair_ladder - before.pair_ladder == (ladder ? 1 : 0) &&
              after.pairs - before.pairs == (ladder ? o * (o + 1) / 2 : 0) &&
              after.hole_slice == before.hole_slice,
          what + ": requests");
    check(r.omega.closed_shell(), what + ": form of omega");
    identical(expanded(r.omega), wanted.omega, what + " (spin blocks)");
    same_energy(r.energy, wanted.energy, what);
    const auto from_ao = residual(closed, ao, t);
    identical(expanded(from_ao.omega), wanted.omega, what + " (AO backend)");
    same_energy(from_ao.energy, wanted.energy, what + " (AO backend)");
    return r;
}

template <RealScalar R> void fixture(const std::vector<Case>& cases) {
    int compared = 0;
    for (const Case& c : cases) {
        if (!c.name.starts_with("closed-shell-")) {
            continue;
        }
        const Problem<R> p = spatial_problem<R>(c);
        check(closed_bits(p) <= scalar_traits<R>::precision(),
              c.name + ": sums may round, " + std::to_string(closed_bits(p)) + " bits");
        // Neither the orbital symmetry nor t(ab, ij) = t(ba, ij) hides a fault.
        const auto r = both(p, c.name);
        identical(expanded(r.omega), amplitudes_of<R>(c, c.omega1, c.omega2), c.name);
        check(r.energy.total() == to<R>(c.energy) - to<R>(c.reference), c.name + ": energy");
        ++compared;
    }
    check(compared == 4, "fixture: number of closed-shell cases");
}

// CC-EQ-118 for a closed shell: (ia|jb) = y alone, two electrons, two orbitals.
// The matrix of the two determinants with closed shells has y beside the diagonal
// and zero on it, so that the energy is y x and omega y - y x^2.
template <RealScalar R> void witness() {
    for (const int k : {-2, 1, 3}) {
        const R x = math::from_integer<R>(k), y(5);
        Problem<R> p = closed_problem<R>(2, {1, 1}, 0, 1);
        p.h = linalg::Matrix<R>(2, 2);
        p.w = linalg::Tensor4<R>(2, 2, 2, 2);
        p.w(0, 1, 0, 1) = p.w(1, 0, 0, 1) = p.w(0, 1, 1, 0) = p.w(1, 0, 1, 0) = y;
        for (auto& c : p.orbitals.c) {
            c = linalg::Matrix<R>(2, 2);
            c(0, 0) = c(1, 1) = R(1);
        }
        Amplitudes<R> t(OrbitalCounts{1, 1});
        t.doubles(alpha, beta)(0, 0, 0, 0) = x;
        p.t = expanded(t);
        const auto r = both(p, "witness");
        check(r.energy.total() == R(y * x) && r.energy.opposite_spin == R(y * x) &&
                  r.omega.doubles(alpha, beta)(0, 0, 0, 0) == R(y - y * x * x) &&
                  r.omega.singles(alpha)(0, 0) == R(0),
              "witness: CC-EQ-118");
    }
}

template <RealScalar R>
void arbitrary(Index n, OrbitalCounts active, Index frozen, std::uint32_t seed,
               const std::string& what, std::uint32_t thin = 1) {
    const auto p = closed_problem<R>(n, active, frozen, seed, thin);
    const int bits = closed_bits(p);
    if (too_short<R>(bits, what)) {
        return;
    }
    const auto r = both(p, what);
    if (scalar_traits<R>::precision() == 53 && n <= 6) {
        identical(expanded(r.omega), p.omega(), what + " (definition)");
        std::cout << what << ": " << bits << " bits\n";
    }
}

// Data that round: omega has its symmetry exactly and a second call the same bits.
template <RealScalar R> void rounded() {
    auto p = closed_problem<R>(6, {3, 3}, 0, 17);
    for (Index k = 0; k < p.w.size(); ++k) {
        p.w.data()[k] /= R(3);
    }
    const AoBackend<R> ao(p.h.view(), p.eri());
    const auto space = reduced(p.space(ao));
    const auto t = reduced(p.t);
    const auto r = residual(space, ao, t), again = residual(space, ao, t);
    const auto &d = r.omega.doubles(alpha, beta), &e = again.omega.doubles(alpha, beta);
    each_double({3, 3}, [&](Index a, Index b, Index i, Index j) {
        check(d(a, b, i, j) == d(b, a, j, i) && d(a, b, i, j) == e(a, b, i, j),
              "rounded data: symmetry or repetition");
    });
}

template <RealScalar R> void refusals() {
    auto p = closed_problem<R>(4, {2, 2}, 0, 3);
    const AoBackend<R> ao(p.h.view(), p.eri());
    const auto blocks = p.space(ao);
    auto closed = reduced(blocks);
    auto t = reduced(p.t);
    refuses([&] { residual(closed, ao, p.t); }, "closed shell and spin blocks are mixed");
    refuses([&] { residual(blocks, ao, t); }, "closed shell and spin blocks are mixed");
    refuses([&] { residual(closed, ao, Amplitudes<R>(OrbitalCounts{1, 2})); },
            "numbers of orbitals");
    refuses([&] { ClosedShell<R>{blocks}; }, "closed-shell reference");
    refuses([&] { SpinBlocks<R>{closed}; }, "both spins");
    const R infinity = math::adjacent(scalar_traits<R>::largest(), true);
    const auto nonfinite = [&](R& x, std::string_view message) {
        for (const R& bad : {infinity, R(infinity - infinity)}) {
            const R old = std::exchange(x, bad);
            fails([&] { residual(closed, ao, t); }, ErrorKind::numerical_failure, message);
            x = old;
        }
    };
    nonfinite(t.singles(alpha)(1, 0), "nonfinite amplitude");
    nonfinite(t.doubles(alpha, beta)(1, 0, 0, 1), "nonfinite amplitude");
    nonfinite(p.h(0, 0), "nonfinite dressed Fock");
    t.singles(alpha)(0, 0) = R(1);
    nonfinite(closed.spins[0].fock(0, 2), "nonfinite correlation energy");
    residual(closed, ao, t);
    // Every intermediate is finite and only the product F t is not.
    auto large = closed_problem<R>(2, {1, 1}, 0, 1);
    large.h = linalg::Matrix<R>(2, 2);
    large.w = linalg::Tensor4<R>(2, 2, 2, 2);
    large.h(1, 1) = scalar_traits<R>::largest() / R(2);
    for (auto& c : large.orbitals.c) {
        c = linalg::Matrix<R>(2, 2);
        c(0, 0) = c(1, 1) = R(1);
    }
    const AoBackend<R> backend(large.h.view(), large.eri());
    const auto space = reduced(large.space(backend));
    Amplitudes<R> eight(OrbitalCounts{1, 1});
    eight.doubles(alpha, beta)(0, 0, 0, 0) = R(8);
    fails([&] { residual(space, backend, eight); }, ErrorKind::numerical_failure,
          "nonfinite residual");
}

// Both spins of a closed shell name the first set, so that a second one is refused,
// whatever part of it is there: by the residual, and by the solver before anything
// else but its options, with an excitation or without.
template <RealScalar R> void second_set() {
    const std::string_view message = "closed shell with a second set of orbitals";
    using Change = std::function<void(SpinSpace<R>&)>;
    const std::vector<Change> changes{[](auto& c) { c.occupied = linalg::Matrix<R>(1, 1); },
                                      [](auto& c) { c.virtuals = linalg::Matrix<R>(1, 1); },
                                      [](auto& c) { c.fock = linalg::Matrix<R>(1, 1); },
                                      [](auto& c) { c.frozen_density = linalg::Matrix<R>(1, 1); },
                                      [](auto& c) { c.energies = linalg::Vector<R>(1); }};
    for (const Index electrons : {Index{1}, Index{0}, Index{3}}) {
        const Chain<R> chain(3, electrons, electrons, false);
        const Amplitudes<R> t(OrbitalCounts{electrons, 3 - electrons});
        const auto refused = [&](ReferenceSpace<R>& space) {
            refuses([&] { residual(space, chain.backend, t); }, message);
            space.gap_limit = R(8); // refused later, as is the limit of no bytes
            SolverOptions<R> o;
            o.memory_limit = 0;
            refuses([&] { solve(space, chain.backend, o); }, message);
            o.max_iterations = 1;
            refuses([&] { solve(space, chain.backend, o); }, "two evaluations");
        };
        for (const Change& change : changes) {
            auto space = reduced(chain.space);
            residual(space, chain.backend, t);
            change(space.spins[1]);
            refused(space);
        }
        auto space = reduced(chain.space);
        space.spins[1] = std::move(reduced(chain.space).spins[0]); // a consistent copy
        refused(space);
    }
}

// Form of the solver: the scalar product and the denominators of the closed shell
// are those of the unique spin-orbital amplitudes, exactly for integers.
template <RealScalar R> void form() {
    for (const OrbitalCounts c : {OrbitalCounts{2, 3}, {3, 2}, {1, 3}, {3, 1}, {1, 1}}) {
        const Chain<R> chain(c.occupied + c.virtuals, c.occupied, c.occupied, false);
        const auto space = reduced(chain.space);
        const ClosedShell<R> closed(space);
        const SpinBlocks<R> blocks(chain.space);
        const auto x = random_closed<R>(c, 5), y = random_closed<R>(c, 6);
        const auto xx = expanded(x), yy = expanded(y);
        const auto of = [](const Amplitudes<R>& t) {
            return [&t](const Position& p) { return cc::detail::element(t, p); };
        };
        check(closed.product(of(x), of(y)) == blocks.product(of(xx), of(yy)) &&
                  closed.product(of(x), of(x)) == blocks.product(of(xx), of(xx)) &&
                  closed.product(of(y), of(x)) == closed.product(of(x), of(y)),
              "form: scalar product");
        // The same from packed vectors, as in the DIIS: the number of the exchanged
        // double matters, not only its place in the block.
        const auto packed = [&closed](const Amplitudes<R>& t) {
            std::vector<R> r(static_cast<std::size_t>(closed.size()));
            closed.for_each([&](const Position& p) {
                r.at(static_cast<std::size_t>(p.index)) = cc::detail::element(t, p);
            });
            return r;
        };
        const auto at = [](const std::vector<R>& t) {
            return [&t](const Position& p) { return t.at(static_cast<std::size_t>(p.index)); };
        };
        const auto px = packed(x), py = packed(y);
        check(closed.product(at(px), at(py)) == blocks.product(of(xx), of(yy)) &&
                  closed.product(at(py), at(px)) == blocks.product(of(yy), of(xx)),
              "form: scalar product of packed vectors");
        if (c.occupied > 1 && c.virtuals > 1) {
            // A double and its exchange, other holes and other particles: the product
            // is -1 in each equal-spin block and zero in the mixed one.
            Amplitudes<R> one(c), exchanged(c);
            auto &d = one.doubles(alpha, beta), &e = exchanged.doubles(alpha, beta);
            d(0, 1, 0, 1) = d(1, 0, 1, 0) = R(1);
            e(1, 0, 0, 1) = e(0, 1, 1, 0) = R(1);
            const auto p1 = packed(one), pe = packed(exchanged);
            const auto b1 = expanded(one), be = expanded(exchanged);
            check(blocks.product(of(b1), of(be)) == R(-2) &&
                      closed.product(at(p1), at(pe)) == R(-2) &&
                      closed.product(at(pe), at(p1)) == R(-2) &&
                      closed.product(at(p1), at(p1)) == R(4),
                  "form: packed double with its exchange");
        }
        const Index ov = c.occupied * c.virtuals;
        check(closed.size() == ov + ov * (ov + 1) / 2, "form: size");
        // Every position once, in the order of the index; the rest is completed.
        Amplitudes<R> part(c);
        Index next = 0;
        closed.for_each([&](const Position& p) {
            check(p.index == next++, "form: order");
            cc::detail::element(part, p) = cc::detail::element(x, p);
        });
        check(next == closed.size(), "form: number of positions");
        closed.complete(part);
        identical(expanded(part), xx, "form: completed");
        std::map<std::pair<bool, Index>, R> wanted;
        blocks.for_each_denominator([&](const Position& p, const R& d) {
            if (p.single ? p.sigma == alpha : p.sigma != p.tau) {
                wanted[{p.single, p.offset}] = d;
            }
        });
        next = 0;
        closed.for_each_denominator([&](const Position& p, const R& d) {
            check(p.index == next++ && wanted.at({p.single, p.offset}) == d, "form: denominators");
        });
        check(next == closed.size(), "form: number of denominators");
    }
}

// Both forms on weakly coupled models: the rows as compare_histories says, the
// results always. See docs/verification/cc.md, "Part C", for the rows of eight
// vectors.
template <RealScalar R> void converged() {
    const bool quick = scalar_traits<R>::precision() <= 113;
    for (const auto& [n, o] : {std::pair<Index, Index>{5, 2}, {5, 3}, {4, 1}, {4, 3}}) {
        if (scalar_traits<R>::precision() > 53 &&
            std::pair(n, o) != std::pair<Index, Index>(5, 2)) {
            break; // one chain, for the time of the test
        }
        const Chain<R> chain(n, o, o, false);
        const auto space = reduced(chain.space);
        for (const Index size : {Index{8}, Index{3}, Index{0}}) {
            SolverOptions<R> options;
            options.diis_size = size;
            if (size == 8) { // below the limit: the results do not depend on the path
                options.residual = options.energy_change = R(8) * eps<R>();
            } else if (!quick) {
                options.residual = options.energy_change = power_of_two<R>(-60);
            }
            const auto a = solve(space, chain.backend, options),
                       b = solve(chain.space, chain.backend, options);
            const std::string what = "converged " + std::to_string(n) + ' ' + std::to_string(o);
            check(a.amplitudes.closed_shell() && !b.amplitudes.closed_shell(), what + ": form");
            const R limit = R(64) * eps<R>();
            compare_histories<R>(a, b, options, limit, what);
            const R off = largest_difference(expanded(a.amplitudes), b.amplitudes);
            check(off <= limit, what + ": amplitudes, off by " + format_decimal(off));
            check(near<R>(a.energy.total(), b.energy.total(), limit) &&
                      near<R>(a.energy.singles, b.energy.singles, limit) &&
                      near<R>(a.energy.same_spin, b.energy.same_spin, limit) &&
                      near<R>(a.energy.opposite_spin, b.energy.opposite_spin, limit) &&
                      near<R>(a.total_energy, b.total_energy, R(limit * R(16))),
                  what + ": energy");
            const auto da = t1_diagnostic(a.amplitudes, scf::Method::rhf),
                       db = t1_diagnostic(b.amplitudes, scf::Method::rhf);
            check(da && db && *da > R(0) && near<R>(*da, *db, limit), what + ": T1 diagnostic");
        }
    }
}

// The plan of the closed shell limits the solver; one byte less is refused.
template <RealScalar R> void memory() {
    const Chain<R> chain(6, 3, 3, false);
    const auto space = reduced(chain.space);
    const Index element = cc::detail::element_bytes<R>();
    for (const Index size : {Index{0}, Index{1}, Index{8}}) {
        const Index plan = cc::detail::plan_closed_shell(6, {3, 3}, size).bytes(element);
        SolverOptions<R> o;
        o.residual = o.energy_change = power_of_two<R>(-10);
        o.diis_size = size;
        o.memory_limit = plan;
        Trace<R> trace;
        cc::detail::solve<R>(space, chain.backend, o, trace);
        // 2 b n^2 of the ladder, b = 6, is the largest phase, as in the plan. Of the
        // 10 n^2 of the matrices the reference and the dressed ones hold 6 n^2 and
        // the projection of a pair one.
        check(trace.planned_bytes == plan && trace.peak_bytes == plan - 3 * 36 * element,
              "memory: peak " + std::to_string(trace.peak_bytes) + " of " + std::to_string(plan));
        o.memory_limit = plan - 1;
        fails([&] { cc::detail::solve<R>(space, chain.backend, o, trace); },
              ErrorKind::invalid_input, std::to_string(plan));
        check(trace.history.empty() && trace.peak_bytes == 0, "memory: refused first");
    }
}

template <RealScalar R> void nothing_to_do() {
    for (const Index electrons : {Index{0}, Index{3}}) {
        const Chain<R> chain(3, electrons, electrons, false);
        SolverOptions<R> o;
        o.memory_limit = 0;
        const auto s = solve(reduced(chain.space), chain.backend, o);
        check(s.history.empty() && s.energy.total() == R(0) && s.amplitudes.closed_shell() &&
                  s.total_energy == chain.space.reference_energy,
              "no excitation");
        const auto d = t1_diagnostic(s.amplitudes, scf::Method::rhf);
        check(electrons == 0 ? !d : d && *d == R(0), "no excitation: T1 diagnostic");
    }
    // Every denominator is checked, here with a gap that is too small.
    const Chain<R> chain(3, 1, 1, false);
    auto space = reduced(chain.space);
    space.gap_limit = R(8);
    fails([&] { solve(space, chain.backend, SolverOptions<R>{}); }, ErrorKind::numerical_failure,
          "singles denominator");
}

template <RealScalar R> void diagnostic() {
    using enum scf::Method;
    const R few = R(4) * eps<R>();
    const auto near_to = [&](const std::optional<R>& x, const R& y) -> bool {
        return x && near<R>(*x, y, R(few * y));
    };
    const R x = R(-3) / R(8);
    Amplitudes<R> one(OrbitalCounts{1, 1});
    one.singles(alpha)(0, 0) = x;
    // |x| / sqrt 2, while the norm of the singles is sqrt 2 |x|.
    const R wanted = R(3) / R(8) / math::sqrt(R(2));
    check(near_to(t1_diagnostic(one, rhf), wanted) &&
              near_to(t1_diagnostic(expanded(one), rhf), wanted),
          "T1: one pair");
    // The squares are 9 + 16 with eight electrons, each spin alone in no form.
    Amplitudes<R> more(OrbitalCounts{4, 2});
    more.singles(alpha)(1, 0) = R(3);
    more.singles(alpha)(0, 3) = R(-4);
    const R five = R(5) / math::sqrt(R(8));
    check(near_to(t1_diagnostic(more, rhf), five) &&
              near_to(t1_diagnostic(expanded(more), rhf), five),
          "T1: eight electrons");
    auto split = expanded(more); // both spins count
    split.singles(beta) = linalg::Matrix<R>(2, 4);
    check(near_to(t1_diagnostic(split, rhf), R(five / math::sqrt(R(2)))), "T1: both spins");
    // Not a function of the doubles.
    more.doubles(alpha, beta)(1, 0, 0, 0) = R(7);
    check(near_to(t1_diagnostic(more, rhf), five), "T1: doubles");
    // Rotations by 3/5, 4/5 of two holes and of the particles.
    const auto turned = [&] {
        Amplitudes<R> r(OrbitalCounts{4, 2});
        const R c = R(3) / R(5), s = R(4) / R(5);
        linalg::Matrix<R> u(4, 4), v(2, 2);
        u(0, 0) = u(3, 3) = v(0, 0) = v(1, 1) = c;
        u(1, 1) = u(2, 2) = R(1);
        u(0, 3) = v(0, 1) = s;
        u(3, 0) = v(1, 0) = -s;
        for (Index i = 0; i < 4; ++i) {
            for (Index a = 0; a < 2; ++a) {
                for (Index j = 0; j < 4; ++j) {
                    for (Index b = 0; b < 2; ++b) {
                        r.singles(alpha)(a, i) += v(b, a) * more.singles(alpha)(b, j) * u(j, i);
                    }
                }
            }
        }
        return r;
    }();
    check(!(turned.singles(alpha)(0, 0) == more.singles(alpha)(0, 0)) &&
              near<R>(*t1_diagnostic(turned, rhf), five, R(R(16) * eps<R>() * five)),
          "T1: rotation");
    // A second copy without interaction: twice the sum and twice the electrons.
    Amplitudes<R> copies(OrbitalCounts{8, 4});
    for (Index i = 0; i < 4; ++i) {
        for (Index a = 0; a < 2; ++a) {
            copies.singles(alpha)(a, i) = copies.singles(alpha)(a + 2, i + 4) =
                more.singles(alpha)(a, i);
        }
    }
    check(near_to(t1_diagnostic(copies, rhf), five), "T1: two copies");
    // Null and zero.
    check(!t1_diagnostic(expanded(one), uhf) && !t1_diagnostic(expanded(one), rohf), "T1: open");
    check(!t1_diagnostic(Amplitudes<R>(OrbitalCounts{0, 3}), rhf) &&
              !t1_diagnostic(Amplitudes<R>({0, 3}, {0, 3}), rhf),
          "T1: no correlated electron");
    for (const auto& zero : {t1_diagnostic(Amplitudes<R>(OrbitalCounts{2, 0}), rhf),
                             t1_diagnostic(Amplitudes<R>({2, 0}, {2, 0}), rhf),
                             t1_diagnostic(Amplitudes<R>(OrbitalCounts{2, 1}), rhf)}) {
        check(zero && *zero == R(0), "T1: zero");
    }
    // Squares beyond the range in both directions.
    if (scalar_traits<R>::precision() <= 113) {
        for (const R& big : {scalar_traits<R>::largest(), scalar_traits<R>::smallest_normal()}) {
            one.singles(alpha)(0, 0) = big;
            check(near_to(t1_diagnostic(one, rhf), R(big / math::sqrt(R(2)))), "T1: range");
        }
    }
    refuses([&] { t1_diagnostic(one, uhf); }, "closed shell without RHF");
    refuses([&] { t1_diagnostic(Amplitudes<R>({2, 1}, {1, 2}), rhf); }, "the spins of RHF differ");
    // Every held matrix has the shape of the counts, before an element is read and
    // before the result without electrons.
    const auto misshapen = [](Amplitudes<R> t, Spin s, Index rows, Index columns) {
        t.singles(s) = linalg::Matrix<R>(rows, columns);
        if (rows > 0 && columns > 0) {
            t.singles(s)(0, 0) = R(R(0) / R(0));
        }
        refuses([&] { t1_diagnostic(t, rhf); }, "cc diagnostics: shape of the singles");
    };
    const OrbitalCounts c{4, 2}, none{0, 3};
    for (const auto& [rows, columns] :
         {std::pair<Index, Index>{4, 2}, {1, 8}, {2, 3}, {3, 4}, {0, 0}}) {
        misshapen(Amplitudes<R>(c), alpha, rows, columns);
        misshapen(Amplitudes<R>(c, c), alpha, rows, columns);
        misshapen(Amplitudes<R>(c, c), beta, rows, columns);
    }
    misshapen(Amplitudes<R>(none), alpha, 3, 1);
    misshapen(Amplitudes<R>(none, none), beta, 3, 1);
    one.singles(alpha)(0, 0) = R(R(0) / R(0));
    fails([&] { t1_diagnostic(one, rhf); }, ErrorKind::numerical_failure, "singles amplitude");
}

// Frozen electrons are not counted: a frozen orbital, coupled to nothing, leaves
// amplitudes and diagnostic as they are without it.
template <RealScalar R> void frozen() {
    const Chain<R> chain(4, 1, 1, false);
    linalg::Matrix<R> h(5, 5);
    linalg::Tensor4<R> w(5, 5, 5, 5);
    h(0, 0) = R(-20);
    for (Index q = 0; q < 4; ++q) {
        for (Index p = 0; p < 4; ++p) {
            h(p + 1, q + 1) = chain.h(p, q);
            for (Index s = 0; s < 4; ++s) {
                for (Index r = 0; r < 4; ++r) {
                    w(p + 1, q + 1, r + 1, s + 1) = chain.w(p, q, r, s);
                }
            }
        }
    }
    const Chain<R> all(std::move(h), std::move(w), 2, 2);
    ReferenceSpace<R> space;
    space.closed_shell = true;
    space.reference_energy = all.space.reference_energy;
    auto& c = space.spins[0];
    const auto& from = all.space.spins[0];
    c.occupied = linalg::Matrix<R>(5, 1);
    c.occupied(1, 0) = R(1);
    c.virtuals = from.virtuals.clone();
    c.frozen_density = linalg::Matrix<R>(5, 5);
    c.frozen_density(0, 0) = R(1);
    c.fock = linalg::Matrix<R>(4, 4);
    c.energies = linalg::Vector<R>(4);
    for (Index q = 0; q < 4; ++q) {
        c.energies(q) = from.energies(q + 1);
        for (Index p = 0; p < 4; ++p) {
            c.fock(p, q) = from.fock(p + 1, q + 1);
        }
    }
    const auto a = solve(space, all.backend, SolverOptions<R>{}),
               b = solve(reduced(chain.space), chain.backend, SolverOptions<R>{});
    const auto x = t1_diagnostic(a.amplitudes, scf::Method::rhf),
               y = t1_diagnostic(b.amplitudes, scf::Method::rhf);
    const R limit = R(16) * eps<R>();
    check(x && y && *y > R(0) && near<R>(*x, *y, limit) &&
              near<R>(a.energy.total(), b.energy.total(), limit),
          "frozen electrons");
}

// The norms and the largest amplitudes, by hand, with numbers of the whole spin.
template <RealScalar R> void summary() {
    using enum Spin;
    const auto reference = [](const std::array<OrbitalCounts, 2>& counts, bool closed) {
        ScfReference<R> r{};
        r.space.closed_shell = closed;
        for (std::size_t s = 0; s < 2; ++s) {
            const auto [o, v] = counts[s];
            if (s == 0 || !closed) {
                r.space.spins[s].occupied = linalg::Matrix<R>(1, o);
                r.space.spins[s].virtuals = linalg::Matrix<R>(1, v);
                r.space.spins[s].energies = linalg::Vector<R>(o + v);
            }
            for (Index p = 0; p < o + v; ++p) { // one frozen orbital, which is not the first
                r.orbitals[s].active.push_back(p == 0 ? 0 : p + 1);
            }
        }
        return r;
    };
    const auto one = reference({{{2, 2}, {2, 2}}}, true);
    Amplitudes<R> t(OrbitalCounts{2, 2});
    t.singles(alpha)(1, 0) = R(2);
    t.singles(alpha)(0, 1) = R(-4);
    const auto set = [&](Index a, Index b, Index i, Index j, const R& x) {
        t.doubles(alpha, beta)(a, b, i, j) = t.doubles(alpha, beta)(b, a, j, i) = x;
    };
    set(0, 0, 0, 0, R(-3));
    set(0, 1, 0, 1, R(5));
    set(1, 0, 0, 1, R(1));
    const auto close = [](const R& x, const R& square) -> bool {
        return near<R>(x, math::sqrt(square), R(R(8) * eps<R>() * x));
    };
    // Singles 2 (4 + 16). Doubles of alpha-beta 9 + 2 (25 + 1), of each equal spin
    // (5 - 1)^2.
    const auto a = summarize(t, one, 2);
    check(close(a.singles_norm, R(40)) && close(a.doubles_norm, R(93)), "summary: norms");
    check(a.singles.size() == 2 && a.singles[0].value == R(-4) && a.singles[0].spin == alpha &&
              a.singles[0].occupied == 2 && a.singles[0].virtuals == 3 &&
              a.singles[1].occupied == 0 && a.singles[1].virtuals == 4,
          "summary: singles");
    // The pair (a, i) = (1, 1) of the second orbitals comes first: it is the larger number.
    const auto& d = a.doubles;
    check(d.size() == 2 && d[0].value == R(5) && d[0].spins == std::array{alpha, beta} &&
              d[0].occupied == std::array<Index, 2>{2, 0} &&
              d[0].virtuals == std::array<Index, 2>{4, 3} && d[1].value == R(-3) &&
              d[1].occupied == std::array<Index, 2>{0, 0} &&
              d[1].virtuals == std::array<Index, 2>{3, 3},
          "summary: doubles");
    check(summarize(t, one, 9).doubles.size() == 3 && summarize(t, one, 0).singles.empty(),
          "summary: no zero amplitude, no more than asked for");

    const auto both = reference({{{2, 2}, {2, 2}}}, false);
    const auto b = summarize(expanded(t), both, 3);
    check(close(b.singles_norm, R(40)) && close(b.doubles_norm, R(93)), "summary: norms, blocks");
    // Equal magnitudes in the order of the solver: alpha first.
    check(b.singles[0].spin == alpha && b.singles[1].spin == beta && b.singles[1].value == R(-4) &&
              b.singles[2].spin == alpha,
          "summary: singles, blocks");
    // Alpha-beta has 5 at (a, b, i, j) = (1, 0, 1, 0), which comes first, and at (0, 1, 0, 1).
    // Each equal spin has 5 - 1 at (0, 1, 0, 1), alpha first. Then the -3 of (0, 0, 0, 0).
    // Orbitals: 0 and 2 occupied, 3 and 4 virtual.
    const auto doubles = summarize(expanded(t), both, 5).doubles;
    const std::vector<DoublesAmplitude<R>> by_hand{{{alpha, beta}, {2, 0}, {4, 3}, R(5)},
                                                   {{alpha, beta}, {0, 2}, {3, 4}, R(5)},
                                                   {{alpha, alpha}, {0, 2}, {3, 4}, R(4)},
                                                   {{beta, beta}, {0, 2}, {3, 4}, R(4)},
                                                   {{alpha, beta}, {0, 0}, {3, 3}, R(-3)}};
    check(std::ranges::equal(doubles, by_hand,
                             [](const auto& x, const auto& y) {
                                 return x.spins == y.spins && x.occupied == y.occupied &&
                                        x.virtuals == y.virtuals && x.value == y.value;
                             }),
          "summary: doubles, blocks");
    // Unequal spins, also in the frozen orbital: the second of alpha, the first of beta.
    auto shapes = reference({{{2, 1}, {1, 3}}}, false);
    shapes.orbitals[1].active = {1, 2, 3, 4};
    Amplitudes<R> u({2, 1}, {1, 3});
    u.singles(beta)(2, 0) = R(1);
    u.doubles(alpha, beta)(0, 2, 1, 0) = R(-1);
    const auto c = summarize(u, shapes, 5);
    check(c.singles.size() == 1 && c.singles[0].spin == beta && c.singles[0].occupied == 1 &&
              c.singles[0].virtuals == 4 && c.doubles.size() == 1 &&
              c.doubles[0].occupied == std::array<Index, 2>{2, 1} &&
              c.doubles[0].virtuals == std::array<Index, 2>{3, 4},
          "summary: unequal spins");

    refuses([&] { summarize(t, both, 5); }, "cc diagnostics: another form");
    refuses([&] { summarize(t, one, -1); }, "cc diagnostics: another form");
    refuses([&] { summarize(u, both, 5); }, "cc diagnostics: another number of orbitals");
    u.singles(beta) = linalg::Matrix<R>(1, 3);
    refuses([&] { summarize(u, shapes, 5); }, "cc diagnostics: shape of the amplitudes");
    t.doubles(alpha, beta)(0, 0, 0, 0) = R(R(0) / R(0));
    fails([&] { summarize(t, one, 5); }, ErrorKind::numerical_failure, "nonfinite amplitude");
}

template <RealScalar R> void run(const std::vector<Case>& cases) {
    fixture<R>(cases);
    witness<R>();
    arbitrary<R>(5, {2, 3}, 0, 41, "o < v", 2);
    arbitrary<R>(6, {3, 2}, 1, 42, "o > v, one frozen", 2);
    arbitrary<R>(4, {1, 3}, 0, 43, "o = 1");
    arbitrary<R>(5, {4, 1}, 0, 44, "v = 1");
    arbitrary<R>(3, {0, 3}, 0, 45, "no electrons");
    arbitrary<R>(3, {3, 0}, 0, 46, "no virtual orbitals");
    if (scalar_traits<R>::precision() == 53) {
        // More than one batch of 32 pairs in the ladder: 36 pairs.
        arbitrary<R>(10, {8, 2}, 0, 47, "36 pairs", 6);
        arbitrary<R>(9, {3, 6}, 0, 48, "larger, o < v", 3);
    }
    rounded<R>();
    refusals<R>();
    second_set<R>();
    form<R>();
    converged<R>();
    memory<R>();
    nothing_to_do<R>();
    diagnostic<R>();
    summary<R>();
    frozen<R>();
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc == 3, "usage: test_cc_closed_shell FIXTURE types|mpfr");
        const auto cases = read_fixture(argv[1]);
        const std::string mode = argv[2];
        if (mode == "types") {
            run<Binary32>(cases);
            run<Binary64>(cases);
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>(cases);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (mode == "mpfr") {
            run<MultiPrecision>(cases);
#endif
        } else {
            check(false, "unknown mode " + mode);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

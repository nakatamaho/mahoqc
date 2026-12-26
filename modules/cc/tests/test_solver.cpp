// The iteration, its stopping rules and its DIIS on models and on the fixture.
// See docs/verification/cc.md, "Part B, second step".
#include "solver_model.hpp"

#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::History, cc::detail::SpinBlocks, cc::detail::Trace, cc::detail::Position,
    cc::detail::Counter;

template <typename R> R eps() { return scalar_traits<R>::epsilon(); }

template <RealScalar R> SolverOptions<R> with(const R& residual, const R& change) {
    SolverOptions<R> o;
    o.residual = residual;
    o.energy_change = change;
    return o;
}

// What must hold for the rows of every run that converged.
template <RealScalar R>
void consistent(const Solution<R>& s, const ReferenceSpace<R>& space,
                const ContractionBackend<R>& backend, const SolverOptions<R>& o) {
    const auto& rows = s.history;
    check(rows.size() >= 2, "a run ends after two evaluations at least");
    for (std::size_t m = 0; m < rows.size(); ++m) {
        const auto& row = rows[m];
        check(row.iteration == static_cast<Index>(m) + 1 &&
                  row.energy_change.has_value() == (m > 0),
              "history: numbers and first row");
        check(m == 0 ||
                  *row.energy_change == R(row.correlation_energy - rows[m - 1].correlation_energy),
              "history: signed energy change");
        check(row.diis_pairs <= std::min(static_cast<Index>(m), o.diis_size) &&
                  row.diis_pairs != 1 && (o.diis_size >= 2 || row.diis_pairs == 0),
              "history: pairs");
        const bool stop =
            m > 0 && row.residual < o.residual && math::abs(*row.energy_change) < o.energy_change;
        check(stop == (m + 1 == rows.size()), "a run ends at the first row that passes both tests");
    }
    check(rows.front().correlation_energy == R(0), "the energy of zero amplitudes");
    // The returned amplitudes are those whose residual was measured.
    const auto again = residual(space, backend, s.amplitudes);
    const SpinBlocks<R> form(space);
    check(cc::detail::norm<R>(
              form, [&](const Position& p) { return cc::detail::element(again.omega, p); }) ==
              rows.back().residual,
          "the residual of the returned amplitudes");
    check(again.energy.total() == rows.back().correlation_energy &&
              s.energy.total() == again.energy.total() &&
              s.energy.singles == again.energy.singles &&
              s.total_energy == R(space.reference_energy + again.energy.total()),
          "the energy of the returned amplitudes");
}

// Software arithmetic of 256 bits needs smaller models and fewer runs.
template <RealScalar R> bool quick() { return scalar_traits<R>::precision() <= 113; }

template <RealScalar R> void stopping() {
    const Chain<R> c(quick<R>() ? 5 : 3, quick<R>() ? 2 : 1, 1, false);
    const SolverOptions<R> plain;
    const auto s = solve(c.space, c.backend, plain);
    consistent(s, c.space, c.backend, plain);

    // Both tests pass at once with loose limits: never in the first evaluation.
    const auto loose = with<R>(R(1000), R(1000));
    const auto two = solve(c.space, c.backend, loose);
    check(two.history.size() == 2, "loose limits: two evaluations");
    consistent(two, c.space, c.backend, loose);

    // Each test alone keeps the run going.
    const auto rows_before = [&](const SolverOptions<R>& o) -> Index {
        const auto run = solve(c.space, c.backend, o);
        consistent(run, c.space, c.backend, o);
        return std::ssize(run.history) - 2; // rows 2, ... that did not stop the run
    };
    check(rows_before(with<R>(plain.residual, R(1000))) >= 1, "the residual test alone");
    check(rows_before(with<R>(R(1000), plain.energy_change)) >= 1, "the energy test alone");

    // The last permitted evaluation counts; one less is a failure that states the
    // last row.
    const Index needed = std::ssize(s.history);
    auto capped = plain;
    capped.max_iterations = needed;
    check(std::ssize(solve(c.space, c.backend, capped).history) == needed,
          "convergence in the last evaluation");
    capped.max_iterations = needed - 1;
    Trace<R> trace;
    std::string message;
    try {
        cc::detail::solve<R>(c.space, c.backend, capped, trace);
    } catch (const Error& e) {
        check(e.kind() == ErrorKind::not_converged && e.location().empty(), "cap: kind");
        message = e.what();
    }
    check(std::ssize(trace.history) == needed - 1, "cap: rows of the trace");
    const auto& last = trace.history.back();
    check(message.find(std::to_string(needed - 1) + " evaluations") != std::string::npos &&
              message.find(format_decimal(last.residual)) != std::string::npos &&
              message.find(format_decimal(*last.energy_change)) != std::string::npos,
          "cap: message " + message);

    // Equality stops nothing. Evaluation 2 is the last permitted one, the other
    // test passes in both runs of a pair, and only the last unit of the threshold
    // differs.
    const auto& second = two.history[1];
    const R change = math::abs(*second.energy_change);
    check(second.residual > plain.residual && change > plain.energy_change,
          "equality: thresholds above the defaults");
    const auto pinned = [&](const R& residual, const R& energy, bool passes) {
        auto o = with<R>(residual, energy);
        o.max_iterations = 2;
        if (passes) {
            check(solve(c.space, c.backend, o).history.size() == 2, "equality: one step above");
        } else {
            fails([&] { solve(c.space, c.backend, o); }, ErrorKind::not_converged,
                  "after 2 evaluations");
        }
    };
    pinned(second.residual, R(1000), false);
    pinned(math::adjacent(second.residual, true), R(1000), true);
    pinned(R(1000), change, false);
    pinned(R(1000), math::adjacent(change, true), true);

    // Limits below the rounding level: the rows stagnate. The factor covers the
    // size of the model and is about ten times the measured plateau.
    SolverOptions<R> tight;
    tight.residual = tight.energy_change = eps<R>() * eps<R>();
    tight.max_iterations = 60;
    trace = {};
    try {
        const auto run = cc::detail::solve<R>(c.space, c.backend, tight, trace);
        consistent(run, c.space, c.backend, tight);
    } catch (const Error& e) {
        check(e.kind() == ErrorKind::not_converged && trace.history.size() == 60,
              std::string("stagnation: ") + e.what());
    }
    R floor(1000);
    for (const auto& row : trace.history) {
        floor = math::min(floor, row.residual);
    }
    check(trace.history.back().residual < R(100) * eps<R>() && floor < R(100) * eps<R>(),
          "stagnation at the rounding level");
}

// A generic system does not reach limits far below rounding: one is fixed here.
void stagnation() {
    const Chain<Binary64> c(6, 3, 2, false);
    SolverOptions<Binary64> o;
    o.residual = o.energy_change = parse_decimal<Binary64>("1e-40");
    o.max_iterations = 40;
    Trace<Binary64> trace;
    fails([&] { cc::detail::solve<Binary64>(c.space, c.backend, o, trace); },
          ErrorKind::not_converged, "after 40 evaluations");
    check(trace.history.size() == 40, "stagnation: rows");
    for (std::size_t m = 30; m < 40; ++m) {
        check(trace.history[m].residual > 0 &&
                  trace.history[m].residual < parse_decimal<Binary64>("1e-14"),
              "stagnation: plateau");
    }
}

// One trace for several runs: it describes the last one only.
template <RealScalar R> void reused_trace() {
    const Chain<R> c(3, 1, 1, false), none(3, 0, 0, false);
    Trace<R> trace;
    const auto run = [&](const Chain<R>& chain, const SolverOptions<R>& o) {
        return cc::detail::solve<R>(chain.space, chain.backend, o, trace);
    };
    auto capped = with<R>(scalar_traits<R>::smallest_normal(), R(1));
    capped.max_iterations = 2;
    const auto exhausted = [&] {
        fails([&] { run(c, capped); }, ErrorKind::not_converged, "2 evaluations");
        check(trace.history.size() == 2 && trace.history[0].iteration == 1 &&
                  trace.planned_bytes > 0 && trace.peak_bytes > 0,
              "trace: rows of the run that failed last");
    };
    const auto clean = [&](const char* what) {
        check(trace.history.empty() && trace.planned_bytes == 0 && trace.peak_bytes == 0,
              std::string("trace: old contents after ") + what);
    };
    exhausted();
    exhausted();
    const SolverOptions<R> o;
    const auto fresh = solve(c.space, c.backend, o), again = run(c, o);
    consistent(again, c.space, c.backend, o); // counts the rows from 1
    check(again.history.size() == fresh.history.size() &&
              trace.history.size() == fresh.history.size(),
          "trace: rows after a failure");
    auto bad = o;
    bad.max_iterations = 1;
    fails([&] { run(c, bad); }, ErrorKind::internal_error, "two evaluations");
    clean("refused options");
    exhausted();
    Chain<R> gap(3, 1, 1, false);
    gap.space.gap_limit = R(1000);
    fails([&] { run(gap, o); }, ErrorKind::numerical_failure, "denominator");
    clean("a refused denominator");
    exhausted();
    check(run(none, o).history.empty(), "trace: no excitation");
    clean("a run without excitations");
}

// Without coupling the residual is zero at once, which passes the smallest limits.
template <RealScalar R> void exact() {
    linalg::Matrix<R> h(3, 3);
    for (Index p = 0; p < 3; ++p) {
        h(p, p) = R(static_cast<int>(p));
    }
    const Chain<R> c(std::move(h), linalg::Tensor4<R>(3, 3, 3, 3), 1, 1);
    const auto tiny =
        with<R>(scalar_traits<R>::smallest_normal(), scalar_traits<R>::smallest_normal());
    const auto s = solve(c.space, c.backend, tiny);
    check(s.history.size() == 2 && s.history[1].residual == R(0) &&
              s.history[1].correlation_energy == R(0) && s.history[1].diis_pairs == 0,
          "exact convergence");
}

// No excitation: no rows, zero energy, amplitudes of the right shape.
template <RealScalar R> void empty() {
    for (const auto& [a, b] : {std::pair{Index{0}, Index{0}}, std::pair{Index{3}, Index{0}},
                               std::pair{Index{3}, Index{3}}}) {
        const Chain<R> c(3, a, b, false);
        auto o = SolverOptions<R>{};
        o.memory_limit = 0; // nothing is allocated for the iteration
        const auto s = solve(c.space, c.backend, o);
        check(s.history.empty() && s.energy.total() == R(0) &&
                  s.total_energy == c.space.reference_energy &&
                  s.amplitudes.counts(alpha).occupied == a &&
                  s.amplitudes.counts(beta).virtuals == 3 - b,
              "no excitation");
    }
    // One electron: singles only, exact at the lowest root of h.
    const Chain<R> one(4, 1, 0, false);
    const auto s = solve(one.space, one.backend, SolverOptions<R>{});
    linalg::Matrix<R> h = one.h.clone();
    linalg::Vector<R> roots(4);
    linalg::symmetric_eigen(h.view(), roots.view());
    check(near<R>(s.total_energy, roots(0), R(32) * SolverOptions<R>{}.residual),
          "one electron: " + format_decimal(R(s.total_energy - roots(0))));
}

template <RealScalar R> void options() {
    const Chain<R> c(3, 1, 1, false);
    const auto bad = [&](auto&& change, std::string_view message) {
        SolverOptions<R> o;
        change(o);
        fails([&] { solve(c.space, c.backend, o); }, ErrorKind::internal_error, message);
    };
    for (const R& x : {R(0), R(-1), R(R(1) / R(0)), R(R(0) / R(0))}) {
        bad([&](auto& o) { o.residual = x; }, "threshold");
        bad([&](auto& o) { o.energy_change = x; }, "threshold");
    }
    bad([](auto& o) { o.max_iterations = 1; }, "two evaluations");
    bad([](auto& o) { o.diis_size = -1; }, "diis_size");
    bad([](auto& o) { o.diis_size = 9; }, "diis_size");
    bad([](auto& o) { o.memory_limit = -1; }, "memory limit");
}

// The defaults of docs/design/cc.md, to the printed digits.
template <RealScalar R> void defaults(const char* residual, const char* change, Index evaluations) {
    const SolverOptions<R> o;
    check(near<R>(o.residual, parse_decimal<R>(residual), R(o.residual / R(200))) &&
              near<R>(o.energy_change, parse_decimal<R>(change), R(o.energy_change / R(200))),
          "default thresholds");
    check(o.max_iterations == evaluations && o.diis_size == 8 && o.memory_limit == 536870912,
          "defaults");
}

// max(8 e^(3/4), 32 e n): `below` is the last n with the first term, which does not depend
// on n; above it the second, which is exact, e being a power of two.
template <RealScalar R> void residual_default(Index below, Index above) {
    const R first = scf::default_options<R>().orbital_gradient;
    for (const Index n : {Index{0}, Index{1}, below}) {
        check(default_residual<R>(n) == first, "default residual: first term");
    }
    for (const Index n : {above, above + 1, above + 100}) {
        const R second = R(power_of_two<R>(6 - static_cast<int>(scalar_traits<R>::precision())) *
                           R(math::from_integer<R>(n)));
        check(default_residual<R>(n) == second && second > first, "default residual: second term");
    }
    check(SolverOptions<R>{}.residual == first, "default residual: options without a molecule");
}

// More evaluations than 100 with the defaults, without DIIS. Two electrons, two
// orbitals: k = (01|01) = 1/16 is the only coupling, the gap is
// 1/4 + 2 (5/32) - 1/16 = 1/2 and the denominator -1. The residual of CC-EQ-118
// is k + t/2 - k t^2, so that the solution near zero is t = 4 - sqrt 17, the energy
// k t, and a step multiplies the error by 1/2 + 2 k t = 0.485 near it.
template <RealScalar R> void many_evaluations() {
    const R k = R(1) / R(16);
    linalg::Matrix<R> h(2, 2);
    h(1, 1) = R(1) / R(4);
    linalg::Tensor4<R> w(2, 2, 2, 2);
    w(0, 0, 1, 1) = w(1, 1, 0, 0) = R(5) / R(32);
    w(0, 1, 0, 1) = w(1, 0, 0, 1) = w(0, 1, 1, 0) = w(1, 0, 1, 0) = k;
    const Chain<R> c(std::move(h), std::move(w), 1, 1);
    check(R(c.space.spins[0].energies(1) - c.space.spins[0].energies(0)) == R(1) / R(2),
          "many evaluations: gap");
    SolverOptions<R> o;
    o.diis_size = 0;
    const auto s = solve(c.space, c.backend, o);
    const R t = R(4) - math::sqrt(R(17)), limit = R(4) * o.residual;
    check(s.history.size() > 100 &&
              near<R>(s.amplitudes.doubles(alpha, beta)(0, 0, 0, 0), t, limit) &&
              near<R>(s.energy.total(), R(k * t), limit),
          "many evaluations: solution");
    std::cout << "many evaluations: " << s.history.size() << '\n';
    o.max_iterations = 100; // a given number replaces the default
    Trace<R> trace;
    fails([&] { cc::detail::solve<R>(c.space, c.backend, o, trace); }, ErrorKind::not_converged,
          "after 100 evaluations");
    check(trace.history.size() == 100, "many evaluations: rows before the limit");
}

// Every denominator is checked, also where the residual is zero.
template <RealScalar R> void denominators() {
    linalg::Matrix<R> h(4, 4);
    for (Index p = 0; p < 4; ++p) {
        h(p, p) = R(static_cast<int>(p));
    }
    const auto run = [&](Index a, Index b, const R& g) {
        Chain<R> c(h.clone(), linalg::Tensor4<R>(4, 4, 4, 4), a, b);
        c.space.gap_limit = g;
        solve(c.space, c.backend, SolverOptions<R>{});
    };
    const R below = R(1) - eps<R>();
    const std::string minus = format_decimal(R(-1));
    run(1, 1, below); // the gaps are 1 and the doubles -2
    fails([&] { run(1, 1, R(1)); }, ErrorKind::numerical_failure,
          "singles denominator, alpha: " + minus + " must be below " + minus);
    fails([&] { run(0, 1, R(1)); }, ErrorKind::numerical_failure,
          "singles denominator, beta: " + minus);
    // The smallest denominator of two equal spins is -4 and of two singles -1.
    const auto check_only = [&](Index a, Index b, const R& g, const R& shift,
                                std::string_view message) {
        Chain<R> c(h.clone(), linalg::Tensor4<R>(4, 4, 4, 4), a, b);
        // An energy that is altered after the reference was made.
        c.space.spins[1].energies(b) -= shift;
        c.space.gap_limit = g;
        fails([&] { solve(c.space, c.backend, SolverOptions<R>{}); }, ErrorKind::numerical_failure,
              message);
    };
    check_only(1, 1, below, R(1) / R(2),
               "singles denominator, beta: " + format_decimal(R(R(-1) / R(2))));
    check_only(1, 1, below, R(2),
               "singles denominator, beta: " + format_decimal(R(1)) + " must be below");
    check_only(1, 1, below, R(R(0) / R(0)), "singles denominator, beta: nonfinite");
    // The factor of the doubles, with the check alone and constructed energies.
    struct Doubles {
        R value;
        void for_each_denominator(const std::function<void(const Position&, const R&)>& f) const {
            f(Position{0, false, alpha, beta, 0}, value);
        }
    };
    cc::detail::check_denominators<R>(Doubles{R(-2) * (R(1) + eps<R>())}, R(1));
    fails([&] { cc::detail::check_denominators<R>(Doubles{R(-2)}, R(1)); },
          ErrorKind::numerical_failure,
          "doubles denominator, alpha beta: " + format_decimal(R(-2)) + " must be below " +
              format_decimal(R(-2)));
    // The limit itself. A negative one would let the denominators 0 and 1 pass.
    struct Single {
        R value;
        void for_each_denominator(const std::function<void(const Position&, const R&)>& f) const {
            f(Position{0, true, alpha, alpha, 0}, value);
        }
    };
    const auto refused = [](const auto& form, const R& g, const std::string& message) {
        fails([&] { cc::detail::check_denominators<R>(form, g); }, ErrorKind::numerical_failure,
              message);
    };
    const R tiny = scalar_traits<R>::smallest_normal(), top = scalar_traits<R>::largest();
    cc::detail::check_denominators<R>(Single{R(-tiny)}, R(0));
    cc::detail::check_denominators<R>(Doubles{R(-tiny)}, R(0));
    refused(Single{R(0)}, R(0), "singles denominator");
    refused(Single{R(0)}, R(-1), "CCSD gap limit " + minus + " is negative");
    refused(Doubles{R(1)}, R(-1), "is negative");
    const R infinity = math::adjacent(top, true);
    for (const R& g : {infinity, R(-infinity), R(infinity - infinity)}) {
        refused(Single{R(-1)}, g, "CCSD nonfinite gap limit");
        refused(Doubles{R(-1)}, g, "CCSD nonfinite gap limit");
    }
    // Twice this g is beyond the range; singles alone do not need it.
    const R wide = top / R(4) * R(3);
    cc::detail::check_denominators<R>(Single{R(-top)}, wide);
    refused(Doubles{R(-top)}, wide, "nonfinite limit of the doubles denominators");
    fails([&] { run(1, 1, R(-1)); }, ErrorKind::numerical_failure, "is negative");
}

// Evaluation 2: singles f_ia / D, doubles <ab||ij> / D, and the energy of
// CC-EQ-011 from them.
template <RealScalar R> void first_step() {
    const auto run = [](const Chain<R>& c, bool coupled) {
        const auto s = solve(c.space, c.backend, with<R>(R(1000), R(1000)));
        const Index n = c.h.rows();
        R singles(0), same(0), opposite(0), products(0), scale(0);
        const auto add = [&](R& sum, const R& x) {
            sum += x;
            scale += math::abs(x);
        };
        for (const Spin x : {alpha, beta}) {
            const auto& sp = c.space.spin(x);
            const Index o = sp.counts().occupied;
            for (Index i = 0; i < o; ++i) {
                for (Index a = o; a < n; ++a) {
                    const R t = sp.fock(a, i) / (sp.energies(i) - sp.energies(a));
                    add(singles, R(sp.fock(i, a) * t));
                    check(near<R>(s.amplitudes.singles(x)(a - o, i), t, R(4) * eps<R>()),
                          "first step: single");
                }
            }
            for (const Spin y : {alpha, beta}) {
                const auto& sq = c.space.spin(y);
                const Index oy = sq.counts().occupied;
                for (Index i = 0; i < o; ++i) {
                    for (Index j = 0; j < oy; ++j) {
                        for (Index a = o; a < n; ++a) {
                            for (Index b = oy; b < n; ++b) {
                                R v = c.w(i, a, j, b);
                                if (x == y) {
                                    v -= c.w(i, b, j, a);
                                }
                                const R d = sp.energies(i) + sq.energies(j) - sp.energies(a) -
                                            sq.energies(b);
                                const R half = R(1) / (x == y ? R(4) : R(2));
                                add(x == y ? same : opposite, R(half * v * v / d));
                                // t_i^a t_j^b; its exchange doubles the equal-spin part.
                                const R t = s.amplitudes.singles(x)(a - o, i) *
                                            s.amplitudes.singles(y)(b - oy, j);
                                const R pair = v * t / R(2);
                                add(products, pair);
                                add(x == y ? same : opposite, pair);
                            }
                        }
                    }
                }
            }
        }
        const R limit = R(64) * eps<R>() * scale;
        check(near<R>(s.energy.singles, singles, limit) &&
                  near<R>(s.energy.same_spin, same, limit) &&
                  near<R>(s.energy.opposite_spin, opposite, limit),
              "first step: energy");
        const R doubles = same + opposite - products;
        if (coupled) {
            check(math::abs(singles) > R(100) * limit && math::abs(products) > R(10) * limit &&
                      !near<R>(s.energy.total(), doubles, R(100) * limit),
                  "first step: f_ia must matter");
        } else {
            check(s.energy.singles == R(0) && products == R(0) &&
                      near<R>(s.energy.total(), doubles, limit),
                  "first step: doubles only");
        }
    };
    run(Chain<R>(5, 2, 2, true), false);
    run(Chain<R>(5, 2, 2, false), true);
    run(Chain<R>(5, 3, 1, false), true);
}

// Two active electrons: the amplitudes and the full CI root of the verifier.
template <RealScalar R> void fixture(const std::string& path) {
    const auto cases = read_fixture(path);
    std::ifstream file(path);
    std::string line, name;
    std::map<std::string, std::vector<std::vector<std::string>>> numeric;
    while (std::getline(file, line)) {
        std::istringstream words(line);
        std::vector<std::string> w;
        for (std::string word; words >> word;) {
            w.push_back(word);
        }
        if (w.size() > 1 && w[0] == "case") {
            name = w[1];
        } else if (w.size() > 1 && w[0] == "numeric") {
            numeric[name].push_back(w);
        }
    }
    const auto parsed = [](const std::string& text) { return parse_decimal<R>(text); };
    Index solved = 0;
    for (const Case& c : cases) {
        const auto& records = numeric[c.name];
        const auto root = std::ranges::find_if(
            records, [](const auto& w) { return w[1] == "solution" && w[2] == "root"; });
        if (root == records.end() || c.complex || (!quick<R>() && solved == 1)) {
            continue;
        }
        ++solved;
        R energy(0);
        Amplitudes<R> t(c.spaces[0].active(), c.spaces[1].active());
        for (const auto& w : records) {
            if (w[1] == "fci" && w[2] == (*root)[3]) {
                energy = parsed(w[3]);
            }
            if (w[1] != "solution" || w[2] == "root") {
                continue;
            }
            const bool single = w[2] == "t1";
            const std::size_t at = single ? 4 : 5;
            const auto index = [&](std::size_t k) -> Index { return std::stoll(w[at + k]); };
            const std::size_t s = w[3] == "beta", u = w[4] == "beta";
            const R x = parsed(w.back());
            if (single) {
                t.singles(spin_of(Index(s)))(index(1) - c.spaces[s].occupied,
                                             index(0) - c.spaces[s].frozen) = x;
            } else {
                const Index i = index(0) - c.spaces[s].frozen, j = index(1) - c.spaces[u].frozen;
                const Index a = index(2) - c.spaces[s].occupied,
                            b = index(3) - c.spaces[u].occupied;
                auto& d = t.doubles(spin_of(Index(s)), spin_of(Index(u)));
                d(a, b, i, j) = x;
                if (s == u) {
                    d(b, a, j, i) = x;
                    d(b, a, i, j) = d(a, b, j, i) = -x;
                }
            }
        }
        const auto p = problem_of<R>(c);
        const DenseBackend<R> backend(p.h, p.w);
        const auto space = p.space(backend);
        // The solution of the verifier has a residual of rounding size.
        const auto r = residual(space, backend, t);
        R most(0);
        compare(r.omega, r.omega, [&](const char*, const R& x, const R&) {
            most = math::max(most, R(math::abs(x)));
        });
        check(most <= R(256) * eps<R>(),
              c.name + ": residual of the solution " + format_decimal(most));
        check(near<R>(R(space.reference_energy + r.energy.total()), energy, R(256) * eps<R>()),
              c.name + ": energy of the solution");
        // The solver reaches it from zero.
        const SolverOptions<R> o;
        const auto s = solve(space, backend, o);
        consistent(s, space, backend, o);
        const R off = largest_difference(s.amplitudes, t);
        check(off <= R(64) * o.residual, c.name + ": amplitudes " + format_decimal(off));
        check(near<R>(s.total_energy, energy, R(64) * o.residual),
              c.name + ": energy " + format_decimal(R(s.total_energy - energy)));
        if (quick<R>()) {
            // With limits near rounding the difference is of that size too.
            SolverOptions<R> tight;
            tight.residual = tight.energy_change = R(512) * eps<R>();
            const auto best = solve(space, backend, tight);
            check(near<R>(best.total_energy, energy, R(4096) * eps<R>()),
                  c.name + ": tight energy");
        }
    }
    check(solved == (quick<R>() ? 4 : 1), "fixture: cases with a solution");
}

// docs/design/cc.md, "Solver": both tests pass far from the solution t = -1.
template <RealScalar R> void near_singular() {
    const R k = R(13) / R(262144); // about 5e-5 hartree
    linalg::Tensor4<R> w(2, 2, 2, 2);
    const R j = (R(1) + R(2) * k) / R(4);
    w(0, 0, 1, 1) = w(1, 1, 0, 0) = j;
    w(0, 1, 0, 1) = w(1, 0, 0, 1) = w(0, 1, 1, 0) = w(1, 0, 1, 0) = k;
    const Chain<R> c(linalg::Matrix<R>(2, 2), std::move(w), 1, 1);
    check(R(c.space.spins[0].energies(0) - c.space.spins[0].energies(1)) == R(-1) / R(2),
          "near singular: denominator");
    Amplitudes<R> t({1, 1}, {1, 1});
    t.doubles(alpha, beta)(0, 0, 0, 0) = -1;
    check(residual(c.space, c.backend, t).omega.doubles(alpha, beta)(0, 0, 0, 0) == 0,
          "near singular: -1 is a solution");
    const auto s = solve(c.space, c.backend, SolverOptions<R>{});
    check(s.history.size() == 2 && s.history[1].residual > parse_decimal<R>("4.9e-5") &&
              math::abs(*s.history[1].energy_change) < parse_decimal<R>("3e-9") &&
              s.amplitudes.doubles(alpha, beta)(0, 0, 0, 0) == -k,
          "near singular: accepted far from the solution");
}

// A coupling whose square is below the smallest number of binary32, with a gap so
// small that the energy is not: nothing is lost on the way.
template <RealScalar R> Solution<R> small_coupling() {
    const R k = power_of_two<R>(-80);
    linalg::Tensor4<R> w(2, 2, 2, 2);
    w(0, 1, 0, 1) = w(1, 0, 0, 1) = w(0, 1, 1, 0) = w(1, 0, 1, 0) = k;
    linalg::Matrix<R> h(2, 2);
    h(1, 1) = power_of_two<R>(-41);
    const Chain<R> c(std::move(h), std::move(w), 1, 1);
    SolverOptions<R> o;
    o.residual = o.energy_change = power_of_two<R>(-100);
    return solve(c.space, c.backend, o);
}
template <RealScalar R, RealScalar Wide> void range() {
    const auto s = small_coupling<R>();
    const auto fine = small_coupling<Wide>();
    const auto close = [](const R& x, const Wide& y) {
        const Wide limit = math::abs(y) * math::convert<Wide>(R(8) * eps<R>());
        return near<Wide>(math::convert<Wide>(x), y, limit);
    };
    const auto t = [](const auto& x) { return x.amplitudes.doubles(alpha, beta)(0, 0, 0, 0); };
    check(close(s.total_energy, fine.total_energy) && close(t(s), t(fine)) &&
              near<R>(s.energy.total(), R(-power_of_two<R>(-120)), power_of_two<R>(-130)),
          "range: small coupling, " + format_decimal(s.energy.total()));
}

// Histories made by hand. The space has only k alpha singles.
template <RealScalar R> struct Singles {
    ReferenceSpace<R> space;
    explicit Singles(Index k) {
        space.spins[0].occupied = linalg::Matrix<R>(k + 1, 1);
        space.spins[0].virtuals = linalg::Matrix<R>(k + 1, k);
        space.spins[0].energies = linalg::Vector<R>(k + 1);
    }
    static Amplitudes<R> vector(const std::vector<R>& x) {
        Amplitudes<R> t({1, std::ssize(x)}, {0, 0});
        for (std::size_t a = 0; a < x.size(); ++a) {
            t.singles(alpha)(static_cast<Index>(a), 0) = x[a];
        }
        return t;
    }
};

template <RealScalar R> void diis() {
    using V = std::vector<R>;
    const Singles<R> model(2);
    const SpinBlocks<R> form(model.space);
    check(form.size() == 2, "diis: size");
    // The pairs (corrected, step) in order; the result and the number used.
    const auto run = [&](Index limit, const std::vector<std::pair<V, V>>& pairs) {
        const Index bytes = 4 * limit * cc::detail::element_bytes<R>();
        Counter counter(bytes, bytes);
        History<R, SpinBlocks<R>> history(form, limit, counter);
        check(counter.live() == bytes, "diis: charged storage");
        auto t = Singles<R>::vector({R(0), R(0)});
        for (const auto& [corrected, step] : pairs) {
            history.add(Singles<R>::vector({R(corrected[0] - step[0]), R(corrected[1] - step[1])}),
                        Singles<R>::vector(step));
        }
        const Index used = history.next(t);
        return std::tuple{V{t.singles(alpha)(0, 0), t.singles(alpha)(1, 0)}, used, history.size()};
    };
    const auto expect = [&](Index limit, const std::vector<std::pair<V, V>>& pairs, const V& x,
                            Index used, Index left, const std::string& what) {
        const auto [t, n, size] = run(limit, pairs);
        check(n == used && size == left, "diis, " + what + ": pairs");
        const R limit_of = R(64) * eps<R>() * (R(1) + math::abs(x[0]) + math::abs(x[1]));
        check(near<R>(t[0], x[0], limit_of) && near<R>(t[1], x[1], limit_of),
              "diis, " + what + ": vector " + format_decimal(t[0]) + ' ' + format_decimal(t[1]));
    };
    const std::pair<V, V> a{{8, 0}, {1, 0}}, b{{0, 4}, {0, 1}}, c{{4, 4}, {0, 2}},
        zero{{3, 5}, {0, 0}}, zero2{{6, 7}, {0, 0}};
    expect(8, {a}, {8, 0}, 0, 1, "one pair");
    expect(8, {a, b}, {4, 2}, 2, 2, "two orthogonal steps");
    // Steps (1,0) and (0,2): coefficients 4/5 and 1/5.
    expect(8, {a, c}, {R(36) / R(5), R(4) / R(5)}, 2, 2, "unequal steps");
    expect(2, {zero, a, b}, {4, 2}, 2, 2, "the oldest pair is dropped at the limit");
    // Dependent steps are rejected; the oldest pair goes.
    expect(8, {b, b}, {0, 4}, 0, 1, "fallback to the newest plain step");
    expect(8, {a, a, b}, {4, 2}, 2, 2, "retry without the oldest pair");
    // Four and then three steps in a plane or on a line have no unique solution;
    // the last two, 2 and 3 on that line, cancel with the coefficients 3 and -2.
    expect(8, {a, b, c, {{1, 1}, {0, 3}}}, {10, 10}, 2, 2, "two rejections in a row");
    expect(8, {zero, zero2}, {6, 7}, 0, 1, "zero steps keep the newest pair");
    // The slots of dropped pairs are used again.
    {
        const Index bytes = 8 * cc::detail::element_bytes<R>();
        Counter counter(bytes, bytes);
        History<R, SpinBlocks<R>> history(form, 2, counter);
        auto t = Singles<R>::vector({R(0), R(0)});
        const auto add = [&](const V& step) {
            history.add(Singles<R>::vector({1, 1}), Singles<R>::vector(step));
        };
        add({1, 0});
        add({1, 0});
        check(history.next(t) == 0 && history.size() == 1, "diis: rejected");
        add({0, 1});
        check(history.next(t) == 2 &&
                  near<R>(t.singles(alpha)(0, 0), R(3) / R(2), R(8) * eps<R>()) &&
                  near<R>(t.singles(alpha)(1, 0), R(3) / R(2), R(8) * eps<R>()),
              "diis: a free slot");
        // The error of a pair stays its own step, not the jump just made.
        check(history.next(t) == 2 && near<R>(t.singles(alpha)(0, 0), R(3) / R(2), R(8) * eps<R>()),
              "diis: the errors after an extrapolation");
        add({0, 0});
        check(history.next(t) == 2 && near<R>(t.singles(alpha)(0, 0), R(1), R(8) * eps<R>()),
              "diis: a zero step wins");
    }
    // Accepted coefficients of about -9 and 10 whose sum of products overflows.
    const R huge = scalar_traits<R>::largest() / R(4);
    const auto [t, used, left] =
        run(8, {{{huge, R(0)}, {R(1), R(0)}}, {{R(-huge), R(0)}, {R(9) / R(10), R(1) / R(100)}}});
    check(used == 0 && left == 1 && t[0] == -huge, "diis: nonfinite extrapolate");
    // The same history with ordinary numbers is accepted.
    check(std::get<1>(run(8, {{{R(1), R(0)}, {R(1), R(0)}},
                              {{R(-1), R(0)}, {R(9) / R(10), R(1) / R(100)}}})) == 2,
          "diis: the finite counterpart");
}

// A common factor near either end of the range changes no coefficient.
template <RealScalar R> void scaling(int exponent) {
    const Singles<R> model(3);
    const SpinBlocks<R> form(model.space);
    const auto run = [&](const R& factor) {
        const Index bytes = 24 * cc::detail::element_bytes<R>();
        Counter counter(bytes, bytes);
        History<R, SpinBlocks<R>> history(form, 4, counter);
        auto t = Singles<R>::vector({0, 0, 0});
        const std::vector<std::array<int, 3>> steps{{7, 1, -2}, {1, -5, 3}, {2, 3, 4}};
        for (const auto& x : steps) {
            const Amplitudes<R> step =
                Singles<R>::vector({R(factor * R(x[0])), R(factor * R(x[1])), R(factor * R(x[2]))});
            history.add(Singles<R>::vector({0, 0, 0}), step);
        }
        check(history.next(t) == 3, "scaling: pairs");
        const R norm =
            cc::detail::norm<R>(form, [&](const Position& p) { return cc::detail::element(t, p); });
        return std::array<R, 4>{t.singles(alpha)(0, 0), t.singles(alpha)(1, 0),
                                t.singles(alpha)(2, 0), norm};
    };
    // Three independent steps of three numbers: the extrapolate is of rounding
    // size only if a step solves the system; here the affine minimum is not zero.
    const auto plain = run(R(1));
    check(plain[3] > R(1) / R(100), "scaling: the extrapolate is not zero");
    for (const int k : {exponent, -exponent}) {
        const auto far = run(power_of_two<R>(k));
        for (std::size_t i = 0; i < 4; ++i) {
            // Exact for a power of two, up to numbers that become subnormal.
            check(near<R>(R(far[i] / power_of_two<R>(k)), plain[i], R(16) * eps<R>()),
                  "scaling: element " + std::to_string(i));
        }
    }
    // The norm of the smallest number is not zero, of the largest is finite.
    for (const R& x : {scalar_traits<R>::smallest_normal(), scalar_traits<R>::largest()}) {
        const auto one = Singles<R>::vector({0, x, 0});
        check(cc::detail::norm<R>(
                  form, [&](const Position& p) { return cc::detail::element(one, p); }) == x,
              "range of the norm");
    }
    const R top = scalar_traits<R>::largest();
    const auto two = Singles<R>::vector({top, top, 0});
    fails(
        [&] {
            cc::detail::norm<R>(form,
                                [&](const Position& p) { return cc::detail::element(two, p); });
        },
        ErrorKind::numerical_failure, "nonfinite residual norm");
}

// The unique elements: every one once, and the other elements from them.
template <RealScalar R> void unique() {
    const Chain<R> c(5, 3, 2, false);
    const SpinBlocks<R> form(c.space);
    // 3*2 + 2*3 singles, 3*1 + 1*3 + 6*6 doubles.
    check(form.size() == 12 + 6 + 36, "unique amplitudes: number");
    auto t = random_amplitudes<R>({3, 2}, {2, 3}, 3);
    Index next = 0;
    R count(0);
    form.for_each([&](const Position& p) {
        check(p.index == next++, "unique amplitudes: order");
        R& x = cc::detail::element(t, p);
        count += x * x;
        x += R(5); // the others are now wrong
    });
    check(next == form.size(), "unique amplitudes: walk");
    // CC-EQ-022 over the full blocks: equal spins count four times.
    const auto same = random_amplitudes<R>({3, 2}, {2, 3}, 3);
    R full(0);
    compare(same, same, [&](const char* block, const R& x, const R&) {
        const std::string_view b = block;
        full += x * x / (b == "omega2 alpha alpha" || b == "omega2 beta beta" ? R(4) : R(1));
    });
    check(full == count && full > R(0), "the norm");
    const auto get = [&](const Position& p) { return cc::detail::element(same, p); };
    check(form.product(get, get) == count, "the product");
    form.complete(t);
    for (const Spin s : {alpha, beta}) {
        const auto [o, v] = t.counts(s);
        for (Index i = 0; i < o; ++i) {
            for (Index j = 0; j < o; ++j) {
                for (Index a = 0; a < v; ++a) {
                    for (Index b = 0; b < v; ++b) {
                        const R sign = (i < j) == (a < b) ? R(1) : R(-1);
                        const R was = same.doubles(s, s)(a, b, i, j);
                        const R now = i == j || a == b ? was : R(was + sign * R(5));
                        check(t.doubles(s, s)(a, b, i, j) == now, "the dependent elements");
                    }
                }
            }
        }
    }
}

// A nonfinite step and corrected vector end the run and are no DIIS rejection.
template <RealScalar R> void nonfinite() {
    const R big = math::sqrt(scalar_traits<R>::largest()) * R(16);
    linalg::Matrix<R> h(2, 2);
    h(0, 1) = h(1, 0) = big;
    h(1, 1) = R(1) / big;
    const Chain<R> c(std::move(h), linalg::Tensor4<R>(2, 2, 2, 2), 1, 0);
    Trace<R> trace;
    fails([&] { cc::detail::solve<R>(c.space, c.backend, SolverOptions<R>{}, trace); },
          ErrorKind::numerical_failure, "nonfinite step");
    check(trace.history.size() == 1 && trace.history[0].residual == big, "nonfinite step: rows");

    // The loop alone, with a residual that never changes: t grows by steps that
    // are finite until their sum is not.
    Singles<R> model(1);
    model.space.spins[0].energies(1) = R(1);
    const SpinBlocks<R> form(model.space);
    const R most = scalar_traits<R>::largest() / R(4) * R(3);
    for (const Index size : {Index{0}, Index{8}}) {
        auto t = Singles<R>::vector({0}), omega = Singles<R>::vector({0});
        SolverOptions<R> o;
        o.diis_size = size;
        const Index bytes = 16 * cc::detail::element_bytes<R>();
        Counter counter(bytes, bytes);
        std::vector<SolverIteration<R>> rows;
        const auto constant = [&](const Amplitudes<R>&, Amplitudes<R>& r) {
            r.singles(alpha)(0, 0) = most;
            return CorrelationEnergy<R>{R(0), R(0), R(0)};
        };
        fails([&] { cc::detail::iterate<R>(form, constant, o, t, omega, counter, rows); },
              ErrorKind::numerical_failure, "nonfinite corrected amplitude");
        check(rows.size() == 2, "nonfinite corrected amplitude: rows");
    }
    // Energies: the change between two finite ones of opposite sign.
    {
        auto t = Singles<R>::vector({0}), omega = Singles<R>::vector({0});
        SolverOptions<R> o;
        o.diis_size = 0;
        Counter counter(0, 0);
        std::vector<SolverIteration<R>> rows;
        R next = most;
        const auto alternating = [&](const Amplitudes<R>&, Amplitudes<R>& r) {
            r.singles(alpha)(0, 0) = R(1);
            const R energy = std::exchange(next, R(-most));
            return CorrelationEnergy<R>{energy, R(0), R(0)};
        };
        fails([&] { cc::detail::iterate<R>(form, alternating, o, t, omega, counter, rows); },
              ErrorKind::numerical_failure, "CCSD nonfinite energy change");
        check(rows.size() == 1 && rows[0].correlation_energy == most,
              "nonfinite energy change: rows");
    }
    // A finite reference and a finite correlation energy whose sum is not. One
    // electron, gap G and coupling G / 2: evaluation 2 has t = -1/2, E = -G / 4.
    {
        const R top = scalar_traits<R>::largest(), gap = top / R(2);
        linalg::Matrix<R> two(2, 2);
        two(1, 1) = gap;
        two(0, 1) = two(1, 0) = gap / R(2);
        Chain<R> far(std::move(two), linalg::Tensor4<R>(2, 2, 2, 2), 1, 0);
        far.space.reference_energy = R(-top); // synthetic
        fails([&] { cc::detail::solve<R>(far.space, far.backend, with<R>(top, top), trace); },
              ErrorKind::numerical_failure, "CCSD nonfinite total energy");
        check(trace.history.size() == 2 && trace.history[1].correlation_energy == R(-gap / R(4)),
              "nonfinite total energy: converged correlation energy");
        for (const R& x : {math::adjacent(top, true), R(R(0) / R(0))}) {
            far.space.reference_energy = x;
            fails([&] { cc::detail::solve<R>(far.space, far.backend, with<R>(top, top), trace); },
                  ErrorKind::numerical_failure, "CCSD nonfinite reference energy");
            check(trace.history.empty(), "nonfinite reference energy: no evaluation");
        }
    }
    // Input that is not finite is refused, not iterated.
    Chain<R> bad(3, 1, 1, false);
    bad.w(0, 1, 0, 1) = R(R(0) / R(0));
    fails([&] { solve(bad.space, bad.backend, SolverOptions<R>{}); }, ErrorKind::numerical_failure,
          "nonfinite");
}

// The same solution for every length of the history.
template <RealScalar R> void lengths() {
    const Chain<R> c(quick<R>() ? 6 : 4, quick<R>() ? 3 : 1, quick<R>() ? 2 : 1, false);
    std::vector<R> energies;
    std::vector<std::size_t> rows;
    const R limit = R(1024) * eps<R>();
    std::optional<Solution<R>> first;
    for (const Index size : {0, 1, 2, 8}) {
        auto o = with<R>(limit, limit);
        o.diis_size = size;
        auto s = solve(c.space, c.backend, o);
        consistent(s, c.space, c.backend, o);
        rows.push_back(s.history.size());
        check((size < 2) ==
                  std::ranges::all_of(s.history, [](const auto& r) { return r.diis_pairs == 0; }),
              "lengths: extrapolation");
        if (first) {
            check(near<R>(s.total_energy, first->total_energy, R(4) * limit) &&
                      largest_difference(s.amplitudes, first->amplitudes) <= R(4) * limit,
                  "lengths: diis_size " + std::to_string(size));
            if (size == 1) {
                identical(s.amplitudes, first->amplitudes, "lengths: 0 and 1");
            }
        } else {
            first = std::move(s);
        }
    }
    // In binary32 the runs are too short for a difference.
    check(rows[0] == rows[1] && (rows[3] < rows[0] || std::is_same_v<R, Binary32>),
          "lengths: 0 and 1 agree and 8 is faster");
}

// What a whole run holds against the plan and against the limit.
template <RealScalar R> void memory() {
    using Sizes = std::array<Index, 3>; // functions, electrons of each spin
    const bool hardware = scalar_traits<R>::precision() <= 53;
    bool compared = false;
    for (const auto& [n, a, b] :
         hardware ? std::vector<Sizes>{{6, 3, 3}, {8, 4, 1}, {6, 3, 0}, {6, 1, 1}}
                  : std::vector<Sizes>{{4, 2, 2}, {5, 3, 1}}) {
        const Chain<R> c(n, a, b, false);
        for (const Index size :
             hardware ? std::vector<Index>{0, 1, 2, 8} : std::vector<Index>{0, 8}) {
            const Index element = cc::detail::element_bytes<R>();
            const cc::detail::CcsdPlan plan =
                cc::detail::plan_spin_blocks(n, {a, n - a}, {b, n - b}, size);
            SolverOptions<R> o;
            o.residual = o.energy_change = power_of_two<R>(-10);
            o.diis_size = size;
            o.memory_limit = plan.bytes(element);
            Trace<R> trace;
            const auto tight = cc::detail::solve<R>(c.space, c.backend, o, trace);
            const std::string what = "memory " + std::to_string(n) + ' ' + std::to_string(a) + ' ' +
                                     std::to_string(b) + ' ' + std::to_string(size);
            check(trace.planned_bytes == plan.bytes(element) &&
                      trace.peak_bytes <= trace.planned_bytes,
                  what + ": within the plan");
            // Full orbital spaces hold 12 of the 20 n^2 matrix elements outside
            // the ladder and the transformation.
            const Index q = std::max({a * (n - a), b * (n - b), a * (n - b), b * (n - a)});
            if (a > 1 && plan.phase == 3 * q * q) {
                compared = true;
                check(trace.peak_bytes == trace.planned_bytes - 8 * n * n * element,
                      what + ": ring phase");
            }
            o.memory_limit = Index{1} << 40;
            const auto free = solve(c.space, c.backend, o);
            check(free.total_energy == tight.total_energy &&
                      free.history.size() == tight.history.size(),
                  what + ": energy");
            identical(free.amplitudes, tight.amplitudes, what);
            o.memory_limit = plan.bytes(element) - 1;
            trace = {};
            fails([&] { cc::detail::solve<R>(c.space, c.backend, o, trace); },
                  ErrorKind::invalid_input, std::to_string(plan.bytes(element)));
            check(trace.history.empty() && trace.peak_bytes == 0, what + ": refused first");
        }
    }
    check(compared, "memory: no case with the ring as its largest phase");
}

template <RealScalar R> void all(const std::string& path, int exponent) {
    stopping<R>();
    reused_trace<R>();
    exact<R>();
    empty<R>();
    options<R>();
    denominators<R>();
    first_step<R>();
    fixture<R>(path);
    diis<R>();
    scaling<R>(exponent);
    unique<R>();
    nonfinite<R>();
    lengths<R>();
    memory<R>();
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc == 3, "usage: test_cc_solver FIXTURE types|mpfr");
        if (std::string_view(argv[2]) == "types") {
            all<Binary32>(argv[1], 120);
            all<Binary64>(argv[1], 1000);
            defaults<Binary32>("5.13e-5", "4.63e-5", 100);
            defaults<Binary64>("1.46e-11", "4.80e-12", 100);
            residual_default<Binary32>(13, 14);
            residual_default<Binary64>(2047, 2049); // equal at 2048 in exact arithmetic
            near_singular<Binary32>();
            range<Binary32, Binary64>();
            stagnation();
#if defined(MAHOQC_ENABLE_BINARY128)
            all<Binary128>(argv[1], 16000);
            defaults<Binary128>("4.14e-25", "1.71e-26", 100);
            residual_default<Binary128>((Index{1} << 26) - 1, (Index{1} << 26) + 1);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else {
            all<MultiPrecision>(argv[1], 100000);
            defaults<MultiPrecision>("2.14e-57", "6.22e-61", 300);
            residual_default<MultiPrecision>(Index{1} << 61, Index{1} << 62);
            many_evaluations<MultiPrecision>();
#endif
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

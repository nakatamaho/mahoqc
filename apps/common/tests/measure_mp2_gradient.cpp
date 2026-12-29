// Prints the numbers of the calibrations of docs/verification/mp2-gradients.md, "Open calibrations
// of part C" and "of part D"; not a test. tools/reference/gradient-calibration.py runs it for part
// C and makes the tables.
//
// Usage: measure_mp2_gradient DATA_DIRECTORY MODE CASE CORE
//   noise     errors of the gradient in binary64 against 512 bits, one line `run` for each
//             calculation, for two series with the residuals of the SCF and of the response apart
//             and together:
//               accepted  mp2_gradient_run with thresholds of 4^-k of the default
//               below     determinants and multipliers that are not finished, handed to the
//                         functions behind the checks; `stopped`: where the SCF or the solver is at
//                         that residual; a number: a direction of its own from random numbers.
//                         `asked` is the target, `solver` the threshold at which the solver ended
//                         for y and, with its outcome, for the random vector; no threshold of the
//                         production code is applied
//             CASE is one of the energy differences or h2+X, H2 with UHF at X bohr beyond the
//             distance where its solution leaves that of RHF, or path:FILE, a point of part E that
//             tools/reference/mp2-path-calibration.py describes, with its energy and its gradient
//             of 512 bits: see `described`
//   types     errors in the binary types with the default thresholds
//   gradient  all digits of the gradient with the default thresholds and 256 bits, and with those
//             of the energy differences and 512 bits
//   symmetry  covariance defect with the point group; CASE is water, ammonia, methane, o2-uhf or
//             o2-rohf, then a colon and the name of the basis
//   time      seconds of each phase in binary64
//   matrices  the checks of the density matrices of both orders in all types, value over limit; the
//             same for matrices with a planted fault, the number of failed checks and the largest
//             ratio of those with a positive limit; elements between species, occupations, and in
//             binary64 the time of order two. CASE is one of the energy differences, or one of
//             `symmetry` for a run with the point group
//   spaces:NUCLEUS:DIRECTION  for tools/blackbox/compare-mp2-gradients.py: the determinant of the
//             center and of six points with this coordinate moved by up to 0.01 bohr, 512 bits with
//             their default thresholds, no symmetry. For each point its energies without a core and
//             with CORE, residual and threshold of the SCF, and for each spin an upper bound of
//             sine^2 of the largest angle between its occupied, frozen and active spaces and those of
//             the center, in the metric of the center (sine_squared). All digits are printed, since
//             the tool compares them with limits. CASE is one of the energy differences, also as
//             CASE:BASIS with another basis of the library; the number of odd orbitals is then not
//             looked at. `spaces` alone: the center
//   cases     the rows of the table with their cores, for the tool
// The last line of a complete output is `end`.
#include "mp2_gradient_cases.hpp"
#include "mp2_gradient_points.hpp"

#include "equation.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;
using linalg::Vector;
using enum scf::Method;
using R64 = std::type_identity_t<Binary64>;
using Wide = std::type_identity_t<MultiPrecision>;

// ---- determinants ---------------------------------------------------------------------------

// The SCF of a point with other thresholds. H2 begins with the first two orbitals mixed with
// opposite signs in the two spins, all others from the default start.
template <RealScalar R> scf::ScfResult<R> solved(const Point<R>& p, const scf::ScfOptions<R>& o) {
    if (!(p.options.method == uhf && p.problem.n_alpha == p.problem.n_beta))
        return Point<R>::solved(p.problem, o, p.exchange);
    const auto start = scf::solve<R>(p.problem, p.options);
    const Index k = p.problem.overlap.rows();
    scf::ScfGuess<R> guess{Matrix<R>(k, 1), Matrix<R>(k, 1)};
    for (Index m = 0; m < k; ++m) {
        const R g = R(4) * start.coefficients(m, 0) / R(5),
                u = R(3) * start.coefficients(m, 1) / R(5);
        guess.occupied(m, 0) = g + u;
        (*guess.beta)(m, 0) = g - u;
    }
    return scf::solve<R>(p.problem, o, guess);
}

Matrix<R64> product(linalg::ConstMatrixView<R64> a, linalg::ConstMatrixView<R64> b,
                    bool turned = false) {
    using enum linalg::Transpose;
    Matrix<R64> out(turned ? a.columns() : a.rows(), b.columns());
    linalg::multiply(turned ? transpose : none, none, R64(1), a, b, R64(0), out);
    return out;
}

// Random numbers between -1 and 1 that are the same everywhere (Lehmer, 48271 modulo 2^31 - 1).
class Random {
  public:
    explicit Random(int seed) : state_(seed + 1) {
        for (int i = 0; i < 10; ++i)
            next();
    }
    R64 next() {
        state_ = state_ * 48271 % 2147483647;
        return static_cast<Binary64>(2 * state_ - 2147483647) / static_cast<Binary64>(2147483647);
    }

  private:
    std::int64_t state_;
};

// exp(-theta kappa) for a small theta, to rounding.
Matrix<R64> exponential(const Matrix<R64>& kappa, const R64& theta) {
    const Index n = kappa.rows();
    Matrix<R64> turn(n, n), power(n, n);
    for (Index p = 0; p < n; ++p)
        turn(p, p) = power(p, p) = R64(1);
    for (int order = 1; order <= 6; ++order) {
        power = product(power, kappa);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                power(p, q) *= -theta / R64(order);
                turn(p, q) += power(p, q);
            }
    }
    return turn;
}

// The orbitals of a determinant in place of those of a result, with their densities.
void put(scf::ScfResult<R64>& x, std::array<Matrix<R64>, 2> c) {
    const Index k = c[0].rows();
    std::array<Matrix<R64>, 2> density;
    const std::array<Index, 2> occupied{x.n_alpha, x.n_beta};
    x.density = Matrix<R64>(k, k);
    for (std::size_t s = 0; s < 2; ++s) {
        const auto filled = c[s].block(0, 0, k, occupied[s]);
        density[s] = Matrix<R64>(k, k);
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::transpose, R64(1), filled,
                         filled, R64(0), density[s]);
        for (Index q = 0; q < k; ++q)
            for (Index m = 0; m < k; ++m) {
                if (m < q)
                    density[s](m, q) = density[s](q, m);
            }
        for (Index q = 0; q < k; ++q)
            for (Index m = 0; m < k; ++m)
                x.density(m, q) += density[s](m, q);
    }
    x.coefficients = std::move(c[0]);
    if (x.unrestricted) {
        x.unrestricted->density_alpha = std::move(density[0]);
        x.unrestricted->density_beta = std::move(density[1]);
        x.unrestricted->coefficients_beta = std::move(c[1]);
    }
    if (x.restricted_open) {
        x.restricted_open->density_alpha = std::move(density[0]);
        x.restricted_open->density_beta = std::move(density[1]);
    }
}
std::array<Matrix<R64>, 2> orbitals_of(const scf::ScfResult<R64>& x) {
    return {x.coefficients.clone(),
            (x.unrestricted ? x.unrestricted->coefficients_beta : x.coefficients).clone()};
}

// The residual that the SCF would print for the orbitals: that of the first step from them.
R64 residual_of(const Point<R64>& p, const scf::ScfResult<R64>& x) {
    auto o = p.options;
    o.energy_change = o.orbital_gradient = R64(1000);
    const Index k = x.coefficients.rows();
    const auto part = [&](const Matrix<R64>& c, Index count) {
        Matrix<R64> out(k, count);
        for (Index q = 0; q < count; ++q)
            for (Index m = 0; m < k; ++m)
                out(m, q) = c(m, q);
        return out;
    };
    scf::ScfGuess<R64> guess{part(x.coefficients, x.n_alpha)};
    if (x.unrestricted)
        guess.beta = part(x.unrestricted->coefficients_beta, x.n_beta);
    return scf::solve<R64>(p.problem, o, guess).history.front().max_residual;
}

// The reference of p.result without the checks of make_spin_reference, whose gates it is given.
posthf::SpinReference<R64> by_hand(const Point<R64>& p,
                                   const posthf::SpinReference<R64>& finished) {
    const auto& x = p.result;
    posthf::SpinReference<R64> ref;
    ref.method = p.options.method;
    ref.spin_summed = ref.method == rhf;
    ref.measured.gap = finished.measured.gap;
    ref.measured.orbital_gradient = finished.measured.orbital_gradient;
    std::array<Matrix<R64>, 2> density;
    if (x.unrestricted)
        density = {x.unrestricted->density_alpha.clone(), x.unrestricted->density_beta.clone()};
    else if (x.restricted_open)
        density = {x.restricted_open->density_alpha.clone(),
                   x.restricted_open->density_beta.clone()};
    else {
        for (auto& d : density) {
            d = x.density.clone();
            for (Index q = 0; q < d.columns(); ++q)
                for (Index m = 0; m < d.rows(); ++m)
                    d(m, q) /= R64(2);
        }
    }
    auto fock = scf::spin_fock<R64>(p.problem, ref.method, density[0], density[1], false);
    const auto c = orbitals_of(x);
    for (std::size_t s = 0; s < (ref.spin_summed ? 1U : 2U); ++s) {
        posthf::SpinOrbitals<R64> to;
        to.occupied = s == 0 ? x.n_alpha : x.n_beta;
        to.density = std::move(density[s]);
        to.fock_ao = std::move(s == 0 ? fock.alpha : fock.beta);
        const auto over = [&](const Matrix<R64>& orbitals) {
            const Matrix<R64> half = product(to.fock_ao, orbitals);
            return product(orbitals, half, true);
        };
        auto step = scf::canonicalize<R64>({}, over(c[s]), to.occupied, {}, "unfinished orbitals");
        to.coefficients = product(c[s], step.rotation);
        to.energies = std::move(step.energies);
        to.fock = over(to.coefficients);
        if (ref.method == rohf)
            to.rotation = std::move(step.rotation);
        const Index core = std::ssize(finished.spins[s].frozen);
        for (Index i = 0; i < to.occupied; ++i) // the core has the lowest levels
            (i < core ? to.frozen : to.active).push_back(i);
        ref.spins.push_back(std::move(to));
    }
    if (ref.method == rohf)
        ref.common = {x.coefficients.clone(),
                      {},
                      x.n_beta,
                      x.n_alpha - x.n_beta,
                      x.coefficients.columns() - x.n_alpha};
    return ref;
}

// ---- one line for one calculation -----------------------------------------------------------

struct Reference {
    Matrix<Wide> gradient;
    std::optional<Wide> energy{}; // of the determinant, hartree; tested if it is given
    void check_energy(const scf::ScfResult<R64>& x) const {
        check(!energy ||
                  math::abs(Wide(convert<Wide>(x.total) - *energy)) < parse_decimal<Wide>("1e-9"),
              "another state than the reference");
    }
    template <RealScalar R> std::vector<Binary64> errors(const Matrix<R>& g) const {
        std::vector<Binary64> out;
        for (Index a = 0; a < g.columns(); ++a)
            for (Index d = 0; d < 3; ++d)
                out.push_back(math::convert<Binary64>(
                    Wide(math::abs(Wide(convert<Wide>(g(d, a)) - gradient(d, a))))));
        return out;
    }
};

// The net torque and the rounding term of its gate; the largest distance from the centroid.
template <RealScalar R>
std::pair<R, R> torque(const Point<R>& p, const scf_gradient::GradientDiagnostics<R>& x) {
    R most(0), extent(1);
    for (const R& t : x.net_torque)
        most = math::max(most, R(math::abs(t)));
    std::array<R, 3> middle{};
    const auto& nuclei = p.molecule.nuclei();
    for (const auto& n : nuclei)
        for (std::size_t d = 0; d < 3; ++d)
            middle[d] += n.position[d] / math::from_integer<R>(std::ssize(nuclei));
    for (const auto& n : nuclei) {
        R square(0);
        for (std::size_t d = 0; d < 3; ++d)
            square += (n.position[d] - middle[d]) * (n.position[d] - middle[d]);
        extent = math::max(extent, R(math::sqrt(square)));
    }
    return {most, R(x.symmetry_gate * extent)};
}

struct Label {
    std::string series, source, kind;
    R64 asked_scf{}, asked_response{};
    std::string limits{}; // what was applied
};
// Every digit: ratios are formed from these numbers.
std::string digits(const R64& x) { return format_decimal(x); }
void print(const Recipe& recipe, const Label& label, const Point<R64>& p,
           const Reference& reference, const R64& r,
           const response_gradient::RelaxedDensities<R64>& x,
           const scf_gradient::CorrelatedGradient<R64>& g) {
    (void)check_state(recipe, p);
    const auto [net, rounding] = torque(p, g.diagnostics);
    std::cout << "run " << label.series << ' ' << label.source << ' ' << label.kind << " asked "
              << digits(label.asked_scf) << ' ' << digits(label.asked_response) << ' '
              << label.limits << " r " << digits(r) << " r_F " << digits(x.measured.coupling)
              << " s_z " << digits(x.response.residual) << " max|z| "
              << digits(x.response.largest_multiplier) << " torque " << digits(net) << " rounding "
              << digits(rounding) << " rule " << g.diagnostics.torque_rule << " errors";
    for (const R64& e : reference.errors(g.total))
        std::cout << ' ' << digits(e);
    std::cout << std::endl;
}

// ---- noise ----------------------------------------------------------------------------------

// The random directions of each kind: 0 to 31, fixed before the run of 2026-12-28 that the record
// describes; the first three are those of the run before the review.
constexpr int seeds = 32;

void accepted(const Recipe& recipe, Point<R64>& p, const Reference& reference, Index core) {
    const R64 scf_default = scf::default_options<R64>().orbital_gradient,
              response_default = response_gradient::default_response_options<R64>().threshold;
    constexpr Index most = 8;
    const auto part = [](const R64& x, Index k) -> R64 {
        return x / math::integer_power(R64(4), k);
    };
    // Whether the calculation was accepted; one line in either case.
    const auto run = [&](const char* source, Index k, Index l, bool show) {
        Label label{"accepted", source, std::to_string(k) + "," + std::to_string(l),
                    part(scf_default, k), part(response_default, l)};
        try {
            auto o = p.options;
            o.orbital_gradient = label.asked_scf;
            p.result = solved(p, o);
            reference.check_energy(p.result);
            auto with_limit = with<R64>(core);
            with_limit.response_threshold = label.asked_response;
            const Mp2GradientPoint<R64> point{p.gradient, o, p.reduction, nullptr, nullptr};
            const auto x = mp2_gradient_run<R64>(point, with_limit);
            label.limits = "applied " + digits(x.reference.measured.orbital_gradient) + ' ' +
                           digits(x.response.response.threshold);
            if (show)
                print(recipe, label, p, reference, p.result.history.back().max_residual, x.response,
                      x.gradient);
            return true;
        } catch (const Error& e) {
            if (e.kind() == ErrorKind::internal_error || e.kind() == ErrorKind::invalid_input)
                throw;
            if (show)
                std::cout << "refused accepted " << source << ' ' << label.kind << ' '
                          << std::string(e.what()).substr(0, 60) << std::endl;
            return false;
        }
    };
    // The least thresholds that are reached, one after the other.
    Index k = most, l = most;
    while (k > 0 && !run("floor", k, 0, false))
        --k;
    while (l > 0 && !run("floor", k, l, false))
        --l;
    run("floor", k, l, true);
    for (Index i = 0; i <= most; ++i) {
        run("scf", i, l, true);
        run("response", k, i, true);
        run("both", i, i, true);
    }
    run("scf", k, l, false); // the finished determinant stays
}

void below(const Recipe& recipe, Point<R64>& p, const Reference& reference, Index core) {
    const scf::ScfResult<R64>& at = p.result;
    const auto finished =
        posthf::make_spin_reference<R64>({p.problem, p.result, p.options, nullptr, nullptr}, core);
    const auto start = orbitals_of(at);
    const Index n = start[0].columns(), alpha = at.n_alpha, beta = at.n_beta;
    const R64 least = finished.measured.orbital_gradient;
    std::vector<Binary64> targets{least};
    for (int power = 10; power >= 6; --power)
        targets.push_back(R64(1) / math::integer_power(R64(10), Index(power)));

    // The multipliers of a determinant: solved, stopped after a number of steps, or changed by
    // the solution for a random residual.
    enum class Multipliers { solved, stopped, changed };
    const auto contract = [&](Label label, const R64& r, Multipliers which, const R64& target,
                              int seed) -> void {
        const auto ref = by_hand(p, finished);
        const auto mp2 =
            posthf::mp2_densities<R64>(ref, p.problem, {posthf::KeptAmplitudes::active, 512});
        const auto orbitals = response_view(ref);
        const auto densities = response_view(mp2);
        const response_gradient::detail::Equation<R64> equation(orbitals, densities, p.problem,
                                                                false);
        const Vector<R64>& y = equation.right_hand_side();
        const Index size = equation.size();
        const linalg::SymmetricSystem<R64> system{
            [&](auto v, auto image) { equation.apply(v, image); },
            [&](auto v, auto image) { equation.precondition(v, image); }};
        const auto one = [&](Vector<R64> z) {
            Vector<R64> rest(size);
            equation.apply(z, rest);
            R64 s(0), most(0);
            for (Index i = 0; i < size; ++i) {
                rest(i) = y(i) - rest(i);
                s = math::max(s, R64(math::abs(rest(i))));
                most = math::max(most, R64(math::abs(z(i))));
            }
            auto x = equation.relax(z, rest, p.reduction.dropped.columns() > 0);
            x.response.residual = s;
            x.response.largest_multiplier = most;
            p.result.history.back().max_residual = r;
            const auto g = contract_mp2(view(p), ref, mp2, x, std::numeric_limits<Index>::max());
            print(recipe, label, p, reference, r, x, g);
        };
        // The solution with the least threshold that the solver reaches, and this threshold. A
        // vector outside the range of a singular matrix ends at its own size with no solution.
        const auto solve = [&](const Vector<R64>& given,
                               R64 threshold) -> std::pair<Vector<R64>, std::string> {
            for (;; threshold *= R64(4)) {
                auto found = linalg::solve_symmetric<R64>(system, given, {threshold, 200, R64(0)});
                check(found.outcome != linalg::SolverOutcome::invalid_arithmetic,
                      "the solver has no result");
                const bool solved = found.outcome == linalg::SolverOutcome::solved &&
                                    threshold < R64(1) / R64(1000);
                if (solved || threshold > R64(1))
                    return {std::move(found.solution),
                            digits(threshold) + (solved ? " solved" : " unsolved")};
            }
        };
        const R64 tight = least / math::integer_power(R64(4), Index(8));
        if (which == Multipliers::stopped) {
            for (Index step = 1; step <= 60; ++step) {
                auto found = linalg::solve_symmetric<R64>(system, y, {tight, step, R64(0)});
                if (found.outcome != linalg::SolverOutcome::not_converged)
                    return;
                if (found.residual <= R64(1) / R64(1000000)) {
                    label.kind = "stopped";
                    label.asked_response = found.residual;
                    label.limits = "solver " + digits(tight) + " stopped change - -";
                    one(std::move(found.solution));
                }
            }
            return;
        }
        auto [z, how] = solve(y, tight);
        label.limits = "solver " + how + " change ";
        if (which == Multipliers::changed && size > 0) {
            Random random(1000 + seed);
            Vector<R64> sigma(size);
            R64 most(0);
            for (Index i = 0; i < size; ++i) {
                sigma(i) = random.next();
                most = math::max(most, R64(math::abs(sigma(i))));
            }
            const auto [change, outcome] = solve(sigma, tight);
            for (Index i = 0; i < size; ++i)
                z(i) += target / most * change(i);
            label.limits += outcome;
        } else {
            label.limits += "- -";
        }
        one(std::move(z));
    };
    const auto label = [&](const char* source, const std::string& kind, const R64& scf,
                           const R64& response) -> Label {
        return {"below", source, kind, scf, response, {}};
    };

    // All through the same functions without a residual: the floor of this series.
    const R64 rest = residual_of(p, p.result);
    contract(label("floor", "finished", R64(0), R64(0)), rest, Multipliers::solved, R64(0), 0);
    contract(label("response", "stopped", R64(0), R64(0)), rest, Multipliers::stopped, R64(0), 0);
    for (int seed = 0; seed < seeds; ++seed)
        for (const R64& target : targets)
            contract(label("response", std::to_string(seed), R64(0), target), rest,
                     Multipliers::changed, target, seed);

    // Orbitals turned by a random kappa between the classes, so far that the residual is near the
    // target; it is proportional to the angle.
    for (int seed = 0; seed < seeds; ++seed) {
        Random random(seed);
        std::array<Matrix<R64>, 2> kappa{Matrix<R64>(n, n), Matrix<R64>(n, n)};
        for (std::size_t s = 0; s < 2; ++s) {
            const Index occupied = s == 0 ? alpha : beta;
            const auto of_class = [&](Index q) -> int {
                return p.options.method == rohf ? (q >= beta) + (q >= alpha) : (q >= occupied);
            };
            for (Index q = 0; q < n; ++q)
                for (Index r = q; r < n; ++r)
                    if (of_class(r) != of_class(q)) {
                        kappa[s](r, q) = random.next();
                        kappa[s](q, r) = -kappa[s](r, q);
                    }
        }
        if (p.options.method != uhf)
            kappa[1] = kappa[0].clone();
        const auto turn = [&](const R64& theta) {
            std::array<Matrix<R64>, 2> c;
            for (std::size_t s = 0; s < 2; ++s) {
                const Matrix<R64> by = exponential(kappa[s], theta);
                c[s] = product(start[s], by);
            }
            put(p.result, std::move(c));
            return residual_of(p, p.result);
        };
        const R64 trial = R64(1) / R64(1000000), slope = turn(trial) / trial;
        for (const R64& target : targets) {
            const R64 r = turn(target / slope);
            const std::string kind = std::to_string(seed);
            contract(label("scf", kind, target, R64(0)), r, Multipliers::solved, R64(0), seed);
            contract(label("both", kind, target, target), r, Multipliers::changed, target, seed);
        }
    }
    // Where the SCF itself is at such a residual.
    for (const R64& target : targets) {
        auto o = p.options;
        o.energy_change = R64(1000);
        o.orbital_gradient = target;
        p.result = solved(p, o);
        reference.check_energy(p.result);
        const R64 r = p.result.history.back().max_residual;
        contract(label("scf", "stopped", target, R64(0)), r, Multipliers::solved, R64(0), 0);
        contract(label("both", "stopped", target, target), r, Multipliers::changed, target, 0);
    }
}

// The gradient with 512 bits and the thresholds of the energy differences.
Reference reference_of(const Recipe& recipe, Index core, bool stretched) {
    Point<Wide> p(recipe, positions<Wide>(recipe), false, true);
    if (stretched) {
        p.result = solved(p, p.options);
        std::cout << "reference S^2 " << text(p.result.unrestricted->spin_squared) << '\n';
    }
    const std::string state = check_state(recipe, p);
    auto o = with<Wide>(core);
    o.response_threshold = p.options.orbital_gradient;
    const auto run = mp2_gradient_run<Wide>(view(p), o);
    check_thresholds(p, run);
    std::cout << "reference odd orbitals " << state << '\n';
    std::cout << "reference E_raw " << format_decimal(run.energy.total) << " r_F "
              << text(run.response.measured.coupling) << " s_z "
              << text(run.response.response.residual) << " gradient";
    for (Index a = 0; a < run.gradient.total.columns(); ++a)
        for (Index d = 0; d < 3; ++d)
            std::cout << ' ' << text(run.gradient.total(d, a));
    std::cout << std::endl;
    return {run.gradient.total.clone()};
}

void noise(const Recipe& recipe, Index core, const Reference& reference) {
    Point<R64> p(recipe);
    accepted(recipe, p, reference, core);
    below(recipe, p, reference, core);
}

// A point given by a file: lines of a word and its values, positions in bohr.
//   method M   open N   basis NAME   cutoff X (optional)   exchange 0|1   odd ALPHA BETA
//   atom ELEMENT X Y Z (each)   energy E   gradient (all components, 512 bits)
std::pair<Recipe, Reference> described(const std::string& file, const std::string& data) {
    std::ifstream in(file);
    Recipe r{"path", {}, {}, {}};
    r.data = data;
    Reference reference;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream words(line);
        std::string word, x;
        words >> word;
        if (word == "method") {
            words >> x;
            check(x == "rhf" || x == "uhf" || x == "rohf", "no method " + x);
            r.method = x == "rhf" ? rhf : x == "uhf" ? uhf : rohf;
        } else if (word == "open") {
            words >> r.open;
        } else if (word == "basis") {
            words >> r.basis;
        } else if (word == "cutoff") {
            words >> r.cutoff;
        } else if (word == "exchange") {
            words >> r.exchange;
        } else if (word == "odd") {
            words >> r.odd.emplace()[0] >> (*r.odd)[1];
        } else if (word == "atom") {
            words >> r.elements.emplace_back();
            for (std::string& d : r.positions.emplace_back())
                words >> d;
        } else if (word == "energy") {
            words >> x;
            reference.energy = parse_decimal<Wide>(x);
        } else {
            check(word == "gradient", "no word " + word);
            reference.gradient = Matrix<Wide>(3, std::ssize(r.elements));
            for (Index a = 0; a < std::ssize(r.elements); ++a)
                for (Index d = 0; d < 3; ++d) {
                    words >> x;
                    reference.gradient(d, a) = parse_decimal<Wide>(x);
                }
        }
        check(!words.fail(), "a value is missing: " + word);
    }
    check(!r.elements.empty() && r.odd && reference.energy && reference.gradient.columns() > 0,
          "an incomplete point");
    return {std::move(r), std::move(reference)};
}

// ---- types, symmetry, time ------------------------------------------------------------------

template <RealScalar R> void type(const Recipe& recipe, Index core, const Reference& reference) {
    std::cout << "type " << scalar_traits<R>::name << ' ';
    try {
        const Point<R> p(recipe);
        (void)check_state(recipe, p);
        const auto run = mp2_gradient_run<R>(view(p), with<R>(core));
        const auto& g = run.gradient.diagnostics;
        Wide most(0);
        for (Index a = 0; a < run.gradient.total.columns(); ++a)
            for (Index d = 0; d < 3; ++d)
                most = math::max(most, Wide(math::abs(Wide(convert<Wide>(run.gradient.total(d, a)) -
                                                           reference.gradient(d, a)))));
        const R threshold = p.options.orbital_gradient;
        std::cout << "error " << text(most) << " threshold " << text(threshold) << " r "
                  << text(p.result.history.back().max_residual) << " s_z "
                  << text(run.response.response.residual) << " scale " << text(g.term_scale)
                  << " error/threshold " << text(Wide(most / convert<Wide>(threshold)))
                  << " error/(e_scale) "
                  << text(Wide(most / convert<Wide>(R(scalar_traits<R>::epsilon() * g.term_scale))))
                  << " warnings " << run.gradient.warnings.size() << std::endl;
    } catch (const Error& e) {
        std::cout << "refused " << std::string(e.what()).substr(0, 60) << std::endl;
    }
}

Recipe with_symmetry(const std::string& name, const std::string& data) {
    const std::string molecule = name.substr(0, name.find(':'));
    const std::string a = "1.1875", minus = "-1.1875", side = "1.532864964698456404771790012232697";
    Recipe r;
    r.name = name;
    if (molecule == "water") {
        r = symmetric_recipe(rhf);
    } else if (molecule == "ammonia") { // threefold axis
        r.elements = {"N", "H", "H", "H"};
        r.positions = {{"0", "0", "0"},
                       {"1.77", "0", "0.72"},
                       {"-0.885", side, "0.72"},
                       {"-0.885", "-" + side, "0.72"}};
        r.symmetry_distance = "1e-3"; // the positions are rounded; those of the group are used
    } else if (molecule == "methane") {
        r.elements = {"C", "H", "H", "H", "H"};
        r.positions = {
            {"0", "0", "0"}, {a, a, a}, {a, minus, minus}, {minus, a, minus}, {minus, minus, a}};
    } else {
        check(molecule == "o2-uhf" || molecule == "o2-rohf", "no molecule " + name);
        r.elements = {"O", "O"};
        r.positions = {{"0", "0", "0"}, {"0", "0", "2.28"}};
        r.method = molecule == "o2-uhf" ? uhf : rohf;
        r.open = 2;
        r.occupations = {
            {"sigma_g+", {3, 3}}, {"sigma_u+", {2, 2}}, {"pi_g", {2, 0}}, {"pi_u", {2, 2}}};
    }
    r.basis = name.substr(name.find(':') + 1);
    r.data = data;
    return r;
}
template <RealScalar R> void covariance(const Recipe& recipe, Index core) {
    std::cout << "symmetry " << scalar_traits<R>::name << ' ';
    try {
        const Point<R> p(recipe, positions<R>(recipe), true);
        const auto run = mp2_gradient_run<R>(view(p), with<R>(core));
        const auto &total = run.gradient.diagnostics,
                   &reference = run.gradient.reference.diagnostics;
        const auto units = [](const scf_gradient::GradientDiagnostics<R>& x) -> std::string {
            return text(R(*x.symmetry_defect / (scalar_traits<R>::epsilon() * x.term_scale)));
        };
        std::cout << p.group->name << " scale " << text(total.term_scale) << " defect "
                  << text(*total.symmetry_defect) << " gate " << text(total.symmetry_gate)
                  << " units " << units(total) << " reference " << units(reference) << " max|z| "
                  << text(run.response.response.largest_multiplier) << " r "
                  << text(p.result.history.back().max_residual) << " s_z "
                  << text(run.response.response.residual) << std::endl;
    } catch (const Error& e) {
        std::cout << "refused " << std::string(e.what()).substr(0, 160) << std::endl;
    }
}

void time(const Recipe& recipe, Index core) {
    using Clock = std::chrono::steady_clock;
    std::array<R64, 9> least;
    least.fill(scalar_traits<R64>::largest());
    std::optional<Point<R64>> p;
    for (int repeat = 0; repeat < 5; ++repeat) {
        std::size_t phase = 0;
        const auto timed = [&](auto&& f) {
            const auto from = Clock::now();
            f();
            least[phase] = math::min(
                least[phase], R64(std::chrono::duration<Binary64>(Clock::now() - from).count()));
            ++phase;
        };
        if (!p)
            p.emplace(recipe);
        const auto o = with<R64>(core);
        timed([&] { (void)Point<R64>::integrals_of(p->molecule, p->set, recipe.kind); });
        timed([&] { (void)Point<R64>::solved(p->problem, p->options, p->exchange); });
        const posthf::Mp2Reference<R64> determinant{p->problem, p->result, p->options, nullptr,
                                                    nullptr};
        const auto ref = posthf::make_spin_reference<R64>(determinant, core);
        timed([&] { (void)posthf::mp2<R64>(determinant, {core, 512}); });
        posthf::Mp2Densities<R64> mp2;
        timed([&] {
            mp2 =
                posthf::mp2_densities<R64>(ref, p->problem, {posthf::KeptAmplitudes::active, 512});
        });
        response_gradient::RelaxedDensities<R64> x;
        timed([&] {
            x = response_gradient::relaxed_densities<R64>(
                response_view(ref), response_view(mp2), p->problem, p->reduction, nullptr,
                {o.response_threshold, o.response_iterations, false});
        });
        timed(
            [&] { (void)contract_mp2(view(*p), ref, mp2, x, std::numeric_limits<Index>::max()); });
        // What the loop takes from the kernels: every block once.
        const auto source =
            scf_gradient::detail::kernels<R64>(p->molecule, p->set, p->gradient.kind);
        const Index shells = std::ssize(source.sizes), atoms = std::ssize(p->molecule.nuclei());
        timed([&] {
            for (Index i = 0; i < shells; ++i)
                for (Index j = 0; j <= i; ++j) {
                    (void)source.one_electron(i, j);
                    for (Index a = 0; a < atoms; ++a)
                        (void)source.attraction_center(i, j, a);
                    for (Index k = 0; k <= i; ++k)
                        for (Index l = 0; l <= (k == i ? j : k); ++l)
                            (void)source.repulsion(i, j, k, l);
                }
        });
        timed([&] { (void)scf_gradient::hf_gradient<R64>(p->gradient); });
        timed([&] { (void)mp2_gradient_run<R64>(view(*p), o); });
    }
    const std::array<const char*, 9> names{"integrals",   "scf",         "energy",
                                           "densities",   "response",    "contraction",
                                           "derivatives", "hf_gradient", "run"};
    std::cout << "time functions " << p->problem.overlap.rows();
    for (std::size_t i = 0; i < names.size(); ++i)
        std::cout << ' ' << names[i] << ' ' << text(least[i]);
    std::cout << std::endl;
}

// ---- points of the comparison with another program ------------------------------------------

void spaces(const Recipe& recipe, std::optional<Component> moving, Index core) {
    const auto where = positions<Wide>(recipe);
    check(!moving || (moving->first < where.size() && moving->second < 3), "no such coordinate");
    const Point<Wide> center(recipe, where);
    const auto reference = [&](const Point<Wide>& p) {
        return posthf::make_spin_reference<Wide>({p.problem, p.result, p.options, nullptr, nullptr},
                                                 core);
    };
    const auto at_center = reference(center);
    const auto print = [&](int step, const Point<Wide>& p) {
        const auto x = reference(p);
        const auto total = [&](Index frozen) -> std::string {
            return format_decimal(
                posthf::mp2<Wide>({p.problem, p.result, p.options, nullptr, nullptr}, {frozen, 512})
                    .total);
        };
        std::cout << "point " << step << " E_HF " << format_decimal(p.result.total) << " E_all "
                  << total(0) << " E_core " << total(core) << " steps " << p.result.history.size()
                  << " residual " << format_decimal(p.result.history.back().max_residual)
                  << " threshold " << format_decimal(p.options.orbital_gradient);
        for (std::size_t s = 0; s < x.spins.size(); ++s) {
            const auto &a = at_center.spins[s], &b = x.spins[s];
            check(a.occupied == b.occupied && a.frozen == b.frozen && a.active == b.active,
                  "other numbers of orbitals");
            std::vector<Index> occupied;
            for (Index i = 0; i < a.occupied; ++i)
                occupied.push_back(i);
            const auto apart = [&](const std::vector<Index>& list) -> std::string {
                return format_decimal(sine_squared<Wide>(chosen(a.coefficients, list),
                                                         chosen(b.coefficients, list),
                                                         center.data.one_electron.overlap));
            };
            std::cout << " spin " << a.frozen.size() << ' ' << a.active.size() << " occupied "
                      << apart(occupied) << " frozen " << apart(a.frozen) << " active "
                      << apart(a.active);
        }
        std::cout << " odd " << check_state(recipe, p) << std::endl;
    };
    std::cout << "positions";
    for (const auto& nucleus : recipe.positions)
        for (const std::string& x : nucleus)
            std::cout << ' ' << x;
    std::cout << '\n';
    print(0, center);
    if (!moving)
        return;
    for (const int step : steps) { // in units of 0.0025 bohr
        auto moved = where;
        moved[moving->first][moving->second] += Wide(step) * parse_decimal<Wide>("0.0025");
        print(step, Point<Wide>(recipe, moved));
    }
}

// ---- density matrices -----------------------------------------------------------------------

template <RealScalar R> void matrices(const Recipe& recipe, Index core, bool symmetric) {
    using Checks = std::vector<posthf::Mp2DensityCheck<R>>;
    using enum posthf::Mp2Matrices;
    using Clock = std::chrono::steady_clock;
    const std::string start = "matrices " + std::string(scalar_traits<R>::name) + ' ';
    try {
        const Point<R> p(recipe, positions<R>(recipe), symmetric);
        auto options = with<R>(core);
        options.max_order = 2;
        const auto from = Clock::now();
        auto run = mp2_gradient_run<R>(view(p), options);
        const auto middle = Clock::now();
        const auto print = [&](const Checks& checks) {
            for (const auto& x : checks)
                std::cout << start << x.check << ' ' << x.matrix << " spin:" << x.spin
                          << " removed:" << x.removed_spin << " part:" << x.part << " value "
                          << text(x.value) << " limit " << text(x.limit) << " ratio "
                          << (x.limit > R(0) ? text(R(x.value / x.limit)) : "none") << '\n';
        };
        print(run.checks);

        // Faults in what order two is made of, one at a time.
        const posthf::Mp2DensityMatrices<R> m(run.reference, p.problem, p.reduction);
        const auto unrelaxed_d = m.rotate_density(run.densities.correction),
                   relaxed_d = m.rotate_density(run.response.relaxed);
        const auto energies = check_energies(run);
        const auto kept = posthf::order_two_amplitudes(recipe.method);
        const auto amplitudes = [&] {
            return posthf::mp2_densities<R>(run.reference, p.problem, {kept, 4096});
        };
        const auto worst = [&](const char* fault, const rdm::DensityMatrix<R>& density,
                               const posthf::Mp2FrameDensities<R>& d) {
            const auto values = m.check_two(
                relaxed, density, d, m.limits(run.densities, run.response.relaxed), energies);
            // A ratio for a positive limit alone; what fails is counted by the rule of the checks,
            // so that neither a limit of zero nor a number that is not finite is hidden.
            std::optional<R> most;
            int failed = 0;
            for (const auto& x : values.checks) {
                failed += x.passed() ? 0 : 1;
                if (math::is_finite(x.value) && math::is_finite(x.limit) && x.limit > R(0))
                    most = most ? math::max(*most, R(x.value / x.limit)) : R(x.value / x.limit);
            }
            std::cout << start << "fault " << fault << " failed " << failed << " of "
                      << values.checks.size() << " largest ratio " << (most ? text(*most) : "none")
                      << '\n';
        };
        const auto filled = [&](const posthf::Mp2FrameDensities<R>& d, auto&& change) {
            auto x = amplitudes();
            auto t = m.rotate_amplitudes(x);
            for (auto& block : t.blocks)
                for (Index i = 0; i < block.values.size(); ++i)
                    change(block.values(i));
            return m.density_two(d, t);
        };
        const auto none = [](R&) {};
        worst("amplitudes-left-out", filled(relaxed_d, [](R& x) { x = R(0); }), relaxed_d);
        worst("amplitudes-doubled", filled(relaxed_d, [](R& x) { x *= R(2); }), relaxed_d);
        worst("unrelaxed-for-relaxed", filled(unrelaxed_d, none), relaxed_d);
        {
            auto twice = filled(relaxed_d, none);
            m.relax(twice, unrelaxed_d, relaxed_d);
            worst("update-twice", twice, relaxed_d);
        }
        if (recipe.method == rohf) {
            auto x = amplitudes();
            posthf::Mp2FrameAmplitudes<R> unturned{x.kept, std::move(x.amplitudes)};
            worst("amplitudes-not-turned", m.density_two(relaxed_d, unturned), relaxed_d);
            posthf::Mp2FrameDensities<R> own;
            for (const Matrix<R>& d : run.response.relaxed)
                own.spins.push_back(d.clone());
            auto y = amplitudes();
            worst("D-not-turned", m.density_two(own, m.rotate_amplitudes(y)), relaxed_d);
        }
        if (recipe.method == rhf) {
            posthf::Mp2FrameDensities<R> sum;
            sum.spins.push_back(run.response.relaxed[0].clone());
            worst("D-of-both-spins", filled(sum, none), relaxed_d);
        }

        const auto before = Clock::now();
        mp2_order_two<R>(view(p), run,
                         [&](auto, const auto&, const auto& values) { print(values.checks); });
        const auto after = Clock::now();
        const auto seconds = [](auto a, auto b) -> std::string {
            return text(R64(std::chrono::duration<Binary64>(b - a).count()));
        };
        std::cout << start << "seconds run " << seconds(from, middle) << " order-two "
                  << seconds(before, after) << " bytes " << run.plan.order_two << '\n';
        for (const std::size_t kind : {0U, 1U}) {
            const auto& o = run.occupations[kind];
            const auto ends = [&](const linalg::Vector<R>& x) -> std::string {
                return format_decimal(math::convert<Binary64>(x(0))).substr(0, 12) + " to " +
                       format_decimal(math::convert<Binary64>(x(x.size() - 1)));
            };
            std::cout << start << "occupations " << (kind == 0 ? "unrelaxed" : "relaxed") << " sum "
                      << ends(o.spin_summed);
            for (const auto& x : o.spins)
                std::cout << " spin " << ends(x);
            std::cout << '\n';
        }
        if (run.response.measured.species_relaxed)
            std::cout << start << "species D " << text(*run.response.measured.species_relaxed)
                      << " Omega " << text(*run.response.measured.species_energy_weighted)
                      << std::endl;
    } catch (const Error& e) {
        std::cout << start << "refused " << std::string(e.what()).substr(0, 160) << std::endl;
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 5, "wrong arguments");
        const std::string data = argv[1], mode = argv[2], name = argv[3];
        // One precision for each process: `gradient:256` and `gradient:512`.
        establish_numerical_context({.mpfr_precision_bits = mode == "gradient:256" ? 256 : 512});
        const Index core = std::stoi(argv[4]);
        if (mode == "cases") {
            for (const TableCase& row : table_cases(data))
                for (const Index frozen : row.cores)
                    std::cout << "case " << row.recipe.name << ' ' << frozen << '\n';
            std::cout << "end\n";
            return 0;
        }
        const bool stretched = name.starts_with("h2+");
        Recipe recipe;
        if (mode == "noise" && name.starts_with("path:")) {
            const auto [point, reference] = described(name.substr(5), data);
            noise(point, core, reference);
            std::cout << "end\n";
            return 0;
        }
        const bool symmetric = name.find(':') != std::string::npos;
        if (mode == "symmetry" || (mode == "matrices" && symmetric)) {
            recipe = with_symmetry(name, data);
        } else if (stretched) {
            // The distance of measure_stretched_h2 and more.
            const Wide distance =
                parse_decimal<Wide>("2.2513167") + parse_decimal<Wide>(name.substr(3));
            recipe = {
                name, {"H", "H"}, {{"0", "0", "0"}, {"0", "0", format_decimal(distance)}}, {}, uhf};
            recipe.basis = "6-31g";
            recipe.data = data;
            recipe.scf_steps = 5000;
        } else {
            recipe = table_case(name.substr(0, name.find(':')), data).recipe;
            if (symmetric) { // another basis, for `spaces`
                recipe.basis = name.substr(name.find(':') + 1);
                recipe.odd.reset();
            }
        }
        if (mode == "noise") {
            noise(recipe, core, reference_of(recipe, core, stretched));
        } else if (mode == "spaces") {
            spaces(recipe, std::nullopt, core);
        } else if (mode.starts_with("spaces:")) {
            const std::size_t second = mode.find(':', 7);
            check(second != std::string::npos, "wrong arguments");
            spaces(recipe,
                   Component{std::stoul(mode.substr(7)), std::stoul(mode.substr(second + 1))},
                   core);
        } else if (mode == "types") {
            const Reference reference = reference_of(recipe, core, false);
            type<Binary32>(recipe, core, reference);
            type<Binary64>(recipe, core, reference);
#if defined(MAHOQC_ENABLE_BINARY128)
            type<Binary128>(recipe, core, reference);
#endif
        } else if (mode.starts_with("gradient:")) {
            const bool tight = mode == "gradient:512";
            const Point<Wide> p(recipe, positions<Wide>(recipe), false, tight);
            auto o = with<Wide>(core);
            if (tight)
                o.response_threshold = p.options.orbital_gradient;
            const auto run = mp2_gradient_run<Wide>(view(p), o);
            std::cout << "gradient threshold " << text(p.options.orbital_gradient) << " r "
                      << text(p.result.history.back().max_residual) << " s_z "
                      << text(run.response.response.residual) << " epsilon "
                      << text(scalar_traits<Wide>::epsilon()) << " scale "
                      << text(run.gradient.diagnostics.term_scale) << " values";
            for (Index a = 0; a < run.gradient.total.columns(); ++a)
                for (Index d = 0; d < 3; ++d)
                    std::cout << ' ' << format_decimal(run.gradient.total(d, a));
            std::cout << std::endl;
        } else if (mode == "symmetry") {
            covariance<Binary32>(recipe, core);
            covariance<Binary64>(recipe, core);
#if defined(MAHOQC_ENABLE_BINARY128)
            covariance<Binary128>(recipe, core);
#endif
            covariance<Wide>(recipe, core);
        } else if (mode == "matrices") {
            matrices<Binary32>(recipe, core, symmetric);
            matrices<Binary64>(recipe, core, symmetric);
#if defined(MAHOQC_ENABLE_BINARY128)
            matrices<Binary128>(recipe, core, symmetric);
#endif
            matrices<Wide>(recipe, core, symmetric);
        } else {
            check(mode == "time", "wrong arguments");
            time(recipe, core);
        }
        std::cout << "end\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

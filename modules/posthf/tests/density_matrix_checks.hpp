#ifndef MAHOQC_POSTHF_TESTS_DENSITY_MATRIX_CHECKS_HPP
#define MAHOQC_POSTHF_TESTS_DENSITY_MATRIX_CHECKS_HPP

// The checks of the density matrices for test_density_matrices: the rule of the comparison, planted
// defects, every limit by its formula, empty cases, what the checks do not see, refused arguments,
// the flag of an overflow, and the plan. docs/verification/mp2-gradients.md, "Checks of a matrix".

#include "density_matrix_model.hpp"

#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/rdm/derived.hpp"

#include <cfenv>
#include <limits>

namespace mahoqc::posthf::test {
using rdm::DensityMatrix;
using enum ErrorKind;
using enum Mp2Matrices;
namespace response = mahoqc::response_gradient;

constexpr Index unlimited = std::numeric_limits<Index>::max();

template <class F>
void reject(F&& f, std::string_view text, ErrorKind kind, std::string_view location = "") {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location &&
                  std::string_view(e.what()).find(text) != std::string_view::npos,
              "wanted: " + std::string(text) + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + std::string(text));
}
inline const char* name_of(Mp2Matrices kind) { return kind == relaxed ? "relaxed" : "unrelaxed"; }

// Both orders of one pair.
template <RealScalar R> struct Pair {
    DensityMatrix<R> one, two;
};

// ---- checks of a matrix ---------------------------------------------------------------------

template <RealScalar R> std::string text(const R& x) {
    return math::is_finite(x) ? format_decimal(x) : "not finite";
}
template <RealScalar R> using Checks = std::vector<Mp2DensityCheck<R>>;

struct Which {
    std::string_view check, matrix, spin{}, removed{}, part{};
};
template <RealScalar R>
const Mp2DensityCheck<R>& record_of(const Checks<R>& checks, const Which& w,
                                    const std::string& what) {
    const Mp2DensityCheck<R>* found = nullptr;
    for (const auto& x : checks)
        if (x.check == w.check && x.matrix == w.matrix && x.spin == w.spin &&
            x.removed_spin == w.removed && x.part == w.part) {
            test::check(found == nullptr, what + ": a record twice");
            found = &x;
        }
    test::check(found != nullptr, what + ": no record of " + std::string(w.check));
    return *found;
}
// Whether the record has passed, and what the run says if not.
template <RealScalar R>
void expect(const Checks<R>& checks, const Which& w, bool passes, const std::string& what,
            bool numbers = true) {
    const Mp2DensityCheck<R>& x = record_of(checks, w, what);
    const std::string all = what + ", " + std::string(w.check) + " " + std::string(w.spin) +
                            std::string(w.removed) + std::string(w.part) + ": " + text(x.value) +
                            " and " + text(x.limit);
    test::check(x.passed() == passes, all);
    if (passes) {
        require_checks<R>(std::span(&x, 1));
        return;
    }
    std::string wanted = "MP2 density check " + std::string(w.check) + ", " + std::string(w.matrix);
    if (!w.spin.empty())
        wanted += ", spin " + std::string(w.spin);
    if (!w.removed.empty())
        wanted += ", removed spin " + std::string(w.removed);
    if (!w.part.empty())
        wanted += ", " + std::string(w.part);
    wanted += numbers ? ": value=" + text(x.value) + " must be at most " + text(x.limit)
                      : ": an operand, the value or the limit is not finite";
    reject([&] { require_checks<R>(std::span(&x, 1)); }, wanted, numerical_failure);
}

// The rule itself.
template <RealScalar R> void rule() {
    const R top = scalar_traits<R>::largest(), infinity = top * R(2), nan = infinity - infinity;
    const auto passed = [](const R& value, const R& limit, bool usable = true) {
        Mp2DensityCheck<R> x;
        x.check = "trace";
        x.matrix = "unrelaxed";
        x.value = value;
        x.limit = limit;
        x.usable = usable;
        return x.passed();
    };
    const R x = R(3) / R(1024);
    check(passed(x, x) && !passed(math::adjacent(x, true), x) && passed(R(0), R(0)) &&
              !passed(scalar_traits<R>::smallest_normal(), R(0)) && passed(R(0), x),
          "the rule of the comparison");
    check(!passed(nan, x) && !passed(infinity, x) && !passed(x, nan) && !passed(x, infinity) &&
              !passed(infinity, infinity) && !passed(R(0), R(-x)) && !passed(R(0), x, false),
          "numbers that are not finite, or a negative limit");
    // The first one that fails is named.
    Checks<R> list(3);
    list[0].check = "first";
    list[1].check = "second";
    list[2].check = "third";
    list[1].value = list[2].value = R(1);
    reject([&] { require_checks<R>(list); }, "MP2 density check second", numerical_failure);
    // Sums of squares near both ends of the range.
    for (const R& size : {R(top / R(8)), R(scalar_traits<R>::smallest_normal() * R(8)), R(1)}) {
        RootOfSquares<R> sum;
        for (const int y : {3, 0, -4})
            sum.add(R(1), R(R(y) * (size / R(4))));
        const R want = R(5) * (size / R(4));
        check(math::abs(R(sum.root() - want)) <= R(8) * scalar_traits<R>::epsilon() * want,
              "a sum of squares");
        sum.add(R(1), nan);
        check(!math::is_finite(sum.root()), "a sum of squares with a NaN");
    }
    for (const bool last : {false, true}) {
        RootOfSquares<R> sum;
        if (last)
            sum.add(R(1), R(2));
        sum.add(R(1), infinity);
        if (!last)
            sum.add(R(1), R(2));
        check(!math::is_finite(sum.root()), "a sum of squares with an infinity");
    }
}

// A model with everything that the checks take, to be changed.
template <RealScalar R> struct Run {
    MatrixCase<R> c;
    Matrix<R> overlap, kinetic, attraction;
    std::vector<R> eri;
    Mp2Densities<R> mp2;
    std::vector<Matrix<R>> relaxed;
    Mp2CheckEnergies<R> energies;
    bool closed;

    Run(const Files& files, std::string_view name)
        : c(rt::named(files.matrices, name), files.source(rt::named(files.matrices, name))),
          overlap(c.model.overlap.clone()), kinetic(c.model.one_electron.clone()),
          attraction(c.model.k, c.model.k), eri(c.model.eri), closed(c.closed()) {
        c.problem.overlap = overlap;
        c.problem.kinetic = kinetic;
        c.problem.attraction = attraction;
        c.problem.eri = eri;
        mp2 = amplitudes();
        auto x = response::relaxed_densities<R>(rt::views(c.reference), rt::views(mp2), c.problem,
                                                c.model.reduction, nullptr,
                                                response::default_response_options<R>());
        relaxed = std::move(x.relaxed);
        energies = c.energies;
        energies.correction = x.energy_correction;
    }
    Mp2Densities<R> amplitudes() const {
        return posthf::detail::densities<R>(c.reference, c.problem,
                                            order_two_amplitudes(c.model.method), unlimited);
    }
    Mp2DensityMatrices<R> matrices() const { return c.matrices(); }
    std::vector<Matrix<R>>& d(Mp2Matrices kind) {
        return kind == posthf::Mp2Matrices::relaxed ? relaxed : mp2.correction;
    }
    Checks<R> one(Mp2Matrices kind) {
        return kind == posthf::Mp2Matrices::relaxed ? matrices().check_one(mp2, relaxed, energies)
                                                    : matrices().check_one(mp2, energies);
    }
    DensityMatrix<R> two(Mp2Matrices kind) {
        auto t = amplitudes();
        return matrices().density_two(matrices().rotate_density(d(kind)),
                                      matrices().rotate_amplitudes(t));
    }
    Checks<R> check_two(Mp2Matrices kind, const DensityMatrix<R>& two) {
        return matrices()
            .check_two(kind, two, matrices().rotate_density(d(kind)),
                       matrices().limits(mp2, d(kind)), energies)
            .checks;
    }
    std::string_view spin(std::size_t s) const {
        return closed ? "summed" : s == 0 ? "alpha" : "beta";
    }
};

// `target` moved by both signs of four limits, which must fail, and of a quarter, which passes. The
// defect is `weight` times the move.
template <RealScalar R, class Make>
void both_signs(R& target, const Which& w, const std::string& what, Make&& make,
                const std::type_identity_t<R>& weight = R(1)) {
    const R kept = target, limit = record_of(make(), w, what).limit;
    check(limit > R(0), what + ": no limit to exceed for " + std::string(w.check));
    for (const int sign : {1, -1}) {
        target = kept + R(sign) * R(4) * limit / weight;
        const auto checks = make();
        expect<R>(checks, w, false, what);
        // The value is the defect itself, within what was there before.
        const R value = record_of(checks, w, what).value;
        check(value >= R(3) * limit && value <= R(9) * limit,
              what + ": the value of " + std::string(w.check));
        target = kept + R(sign) * limit / R(4) / weight;
        expect<R>(make(), w, true, what);
    }
    target = kept;
    expect<R>(make(), w, true, what);
}
// A NaN and both infinities at `target` make the record fail, whatever else fails. An `operand` is
// tested itself: a product of matrices may leave out a factor that is zero.
template <RealScalar R, class Make>
void not_finite(R& target, const Which& w, const std::string& what, Make&& make,
                bool operand = false) {
    const R kept = target, infinity = scalar_traits<R>::largest() * R(2);
    for (const R& x : {R(infinity - infinity), infinity, R(-infinity)}) {
        target = x;
        const auto checks = make();
        expect<R>(checks, w, false, what, false);
        check(!operand || !record_of(checks, w, what).usable,
              what + ": an operand of " + std::string(w.check) + " is not tested");
    }
    target = kept;
}

template <RealScalar R> void planted(const Files& files, std::string_view name) {
    Run<R> run(files, name);
    const std::string what = std::string(scalar_traits<R>::name) + " " + std::string(name);
    const std::size_t sets = run.c.reference.spins.size();
    const Index n = run.c.model.n;
    // Order of the records.
    const auto order = [&](const Checks<R>& checks, const std::string& want) {
        std::string names;
        for (const auto& x : checks)
            for (const std::string_view part : {x.check, std::string_view(":"), x.spin,
                                                x.removed_spin, x.part, std::string_view(" ")})
                names += part;
        check(names == want, what + ": the records are " + names);
        require_checks<R>(checks);
        // The rule with the limit of each.
        const R infinity = scalar_traits<R>::largest() * R(2);
        for (auto x : checks) {
            const R limit = x.limit;
            x.value = limit;
            const bool equal = x.passed();
            x.value = math::adjacent(limit, true);
            const bool above = x.passed();
            x.limit = infinity;
            check(equal && !above && !x.passed(),
                  what + ": the comparison of " + std::string(x.check));
        }
    };
    const std::string traces = run.closed ? "trace:summed " : "trace:alpha trace:beta ";
    order(run.one(unrelaxed), traces + "theta_trace:occupied theta_trace:virtual energy_one: ");
    order(run.one(relaxed), traces + "energy_one: ");
    for (const Mp2Matrices kind : {unrelaxed, relaxed})
        order(run.check_two(kind, run.two(kind)),
              run.closed ? "partial_trace:alphaalpha partial_trace:alphabeta energy_two: "
                         : "partial_trace:alphaalpha partial_trace:alphabeta "
                           "partial_trace:betaalpha partial_trace:betabeta energy_two: ");

    for (const Mp2Matrices kind : {unrelaxed, relaxed}) {
        const char* matrix = name_of(kind);
        const auto one = [&] { return run.one(kind); };
        const Which energy{"energy_one", matrix};
        for (std::size_t s = 0; s < sets; ++s) {
            const Which trace{"trace", matrix, run.spin(s)};
            both_signs(run.d(kind)[s](n - 1, n - 1), trace, what, one);
            for (Index p : {Index{0}, n - 1}) {
                not_finite(run.d(kind)[s](p, 0), trace, what, one, true);
                not_finite(run.d(kind)[s](p, 0), energy, what, one);
            }
            not_finite(run.c.reference.spins[s].coefficients(1, 1), trace, what, one, true);
            not_finite(run.c.reference.spins[s].fock(1, 1), energy, what, one);
        }
        both_signs(run.energies.singles, energy, what, one);
        both_signs(run.energies.doubles, energy, what, one);
        for (R* x : {&run.energies.singles, &run.energies.doubles})
            not_finite(*x, energy, what, one);
        not_finite(run.overlap(2, 1), {"trace", matrix, run.spin(0)}, what, one, true);
        // The scales alone.
        for (R* x : {&run.eri[7], &run.mp2.sums.magnitudes, &run.mp2.sums.inverses,
                     &run.c.reference.spins.back().energies(0)})
            not_finite(*x, energy, what, one);
        if (kind == relaxed) {
            both_signs(run.energies.correction, energy, what, one);
            not_finite(run.energies.correction, energy, what, one);
        }

        // Occupations: planted in the list, then a matrix whose eigensolver fails.
        auto found = run.matrices().occupations(run.d(kind));
        const auto counted = [&] {
            return run.matrices().check_occupations(kind, run.d(kind), found);
        };
        order(counted(), run.closed ? "occupations:summed "
                                    : "occupations:summed occupations:alpha occupations:beta ");
        both_signs(found.spin_summed(1), {"occupations", matrix, "summed"}, what, counted);
        {
            // An eigensolver that fails for a matrix that is finite.
            Vector<R> kept = std::move(found.spin_summed);
            found.spin_summed = {};
            expect<R>(counted(), {"occupations", matrix, "summed"}, false, what, false);
            found.spin_summed = std::move(kept);
        }
        not_finite(found.spin_summed(1), {"occupations", matrix, "summed"}, what, counted);
        for (std::size_t s = 0; s < found.spins.size(); ++s) {
            both_signs(found.spins[s](1), {"occupations", matrix, run.spin(s)}, what, counted);
            not_finite(found.spins[s](1), {"occupations", matrix, run.spin(s)}, what, counted);
        }
        for (std::size_t s = 0; s < sets; ++s) {
            R& x = run.d(kind)[s](n - 1, 0);
            const R kept = x, infinity = scalar_traits<R>::largest() * R(2);
            for (const R& bad : {R(infinity - infinity), infinity}) {
                x = bad;
                found = run.matrices().occupations(run.d(kind));
                check(found.spin_summed.size() == 0 &&
                          (run.closed ||
                           (found.spins[s].size() == 0 && found.spins[1 - s].size() == n)),
                      what + ": occupations of a matrix that is not finite");
                expect<R>(counted(), {"occupations", matrix, "summed"}, false, what, false);
                if (!run.closed)
                    expect<R>(counted(), {"occupations", matrix, run.spin(s)}, false, what, false);
            }
            x = kept;
        }

        // Order two.
        DensityMatrix<R> two = run.two(kind);
        const auto pairs = [&] { return run.check_two(kind, two); };
        const Which whole{"energy_two", matrix};
        both_signs(run.energies.total, whole, what, pairs);
        for (R* x : {&run.energies.total, &run.c.problem.nuclear_repulsion, &run.eri[11]})
            not_finite(*x, whole, what, pairs);
        for (R* x : {&run.kinetic(1, 0), &run.attraction(0, 0)})
            not_finite(*x, whole, what, pairs, true);
        for (std::size_t s = 0; s < sets; ++s) {
            not_finite(run.d(kind)[s](1, 0), whole, what, pairs, true);
            not_finite(run.c.common() ? run.c.reference.common.coefficients(1, 1)
                                      : run.c.reference.spins[s].coefficients(1, 1),
                       whole, what, pairs, true);
        }
        if (kind == relaxed) {
            // The target has the correction and the limit of energy_one does not change with it.
            both_signs(run.energies.correction, whole, what, pairs);
        } else {
            const R kept = run.energies.correction;
            run.energies.correction = R(1); // not read
            expect<R>(pairs(), whole, true, what);
            run.energies.correction = kept;
        }
        // An element (0 1|0 1) of each block, which two traces of this pair of spins see.
        for (const Index k : {0, 1, 2}) {
            if (run.closed && k == 0)
                continue; // the beta part of a closed shell is that of alpha
            R& x = two.block(k)(0);
            const char *first = k == 0 ? "beta" : "alpha", *second = k == 2 ? "alpha" : "beta";
            both_signs(x, {"partial_trace", matrix, first, second}, what, pairs);
            not_finite(x, {"partial_trace", matrix, first, second}, what, pairs);
            not_finite(x, whole, what, pairs);
            if (k == 1 && !run.closed)
                both_signs(x, {"partial_trace", matrix, second, first}, what, pairs);
        }
        for (std::size_t s = 0; s < sets; ++s)
            not_finite(run.d(kind)[s](1, 0),
                       {"partial_trace", matrix, run.closed ? "alpha" : run.spin(s), "beta"}, what,
                       pairs, true);
    }

    const auto first = [&] { return run.one(unrelaxed); };
    // Theta itself, changed after its traces were measured; what was measured then is not read.
    for (std::size_t s = 0; s < sets; ++s)
        for (const Index p : {Index{0}, run.c.reference.spins[s].occupied - 1,
                              run.c.reference.spins[s].occupied, n - 1}) {
            const auto& set = run.c.reference.spins[s];
            const Which w{
                "theta_trace", "theta", {}, {}, p < set.occupied ? "occupied" : "virtual"};
            Index mu = 0;
            for (Index i = 1; i < run.c.model.k; ++i)
                if (math::abs(set.coefficients(i, p)) > math::abs(set.coefficients(mu, p)))
                    mu = i;
            both_signs(run.mp2.theta[s](mu, p), w, what, first, set.coefficients(mu, p));
            not_finite(run.mp2.theta[s](mu, p), w, what, first);
        }
    {
        const R kept = run.mp2.measured.theta_occupied[0];
        run.mp2.measured.theta_occupied[0] += R(1);
        require_checks<R>(first());
        run.mp2.measured.theta_occupied[0] = kept;
    }
    not_finite(run.energies.doubles, {"theta_trace", "theta", {}, {}, "virtual"}, what, first);
    not_finite(run.mp2.sums.inverses, {"theta_trace", "theta", {}, {}, "virtual"}, what, first);

    // The spectrum of the overlap: refused, or no limit of the frame.
    R& s = run.c.model.reduction.spectrum(0);
    const R kept = s;
    s = scalar_traits<R>::largest() * R(2);
    reject(first, "MP2 nonfinite overlap eigenvalue", numerical_failure);
    s = R(1024); // not in ascending order
    expect<R>(first(), {"trace", "unrelaxed", run.spin(0)}, false, what, false);
    s = kept;

    // Species: made up, the rows and columns between them cleared.
    for (auto& set : run.c.reference.spins)
        for (Index p = 0; p < n; ++p)
            set.labels.push_back({static_cast<std::size_t>(p % 2), p / 2, 0});
    for (Matrix<R>& m : run.mp2.correction)
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                if ((p + q) % 2 == 1)
                    m(p, q) = R(0);
    const std::string species =
        run.closed ? "species:summedwithin "
        : run.c.common()
            ? "species:alphawithin species:alphabetween species:betawithin species:betabetween "
            : "species:alphawithin species:betawithin ";
    std::string names;
    for (const auto& x : first())
        if (x.check == "species")
            names += "species:" + std::string(x.spin) + std::string(x.part) + " ";
    check(names == species, what + ": the records of the species are " + names);
    for (std::size_t set = 0; set < sets; ++set) {
        const Index o = run.c.reference.spins[set].occupied;
        Matrix<R>& m = run.mp2.correction[set];
        for (const auto& [part, p, q] : {std::tuple<const char*, Index, Index>{"within", 0, 1},
                                         {"within", n - 1, n - 2},
                                         {"between", o, o - 1}}) {
            if (std::string_view(part) == "between" && !run.c.common())
                continue;
            if (std::string_view(part) == "within" && (p < o) != (q < o))
                continue;
            const Which w{"species", "unrelaxed", run.spin(set), {}, part};
            both_signs(m(p, q), w, what, first);
            not_finite(m(p, q), w, what, first, true);
        }
        not_finite(run.mp2.sums.amplitudes.scale,
                   {"species", "unrelaxed", run.spin(set), {}, "within"}, what, first);
    }
}

// (p r|q s) by sums of this test, the four indices over the columns of two matrices.
template <RealScalar R>
std::vector<R> integrals_over(std::span<const R> eri, const Matrix<R>& a, const Matrix<R>& b) {
    std::vector<R> x(eri.begin(), eri.end());
    for (const Matrix<R>* c : {&a, &a, &b, &b}) { // the first index goes, the new one comes last
        const Index rest = std::ssize(x) / c->rows();
        std::vector<R> y(place(rest * c->columns()));
        for (Index q = 0; q < c->columns(); ++q)
            for (Index i = 0; i < rest; ++i)
                for (Index m = 0; m < c->rows(); ++m)
                    y[place(i + rest * q)] += (*c)(m, q) * x[place(m + c->rows() * i)];
        x = std::move(y);
    }
    return x;
}

// Every limit against the formula of the design with sums of this test. A limit that is too wide
// is seen by nothing else.
template <RealScalar R>
void limits_by_formula(const Files& files, std::string_view name, bool wide) {
    Run<R> run(files, name);
    const Index k = run.c.model.k, n = run.c.model.n;
    auto& ref = run.c.reference;
    for (auto& set : ref.spins)
        for (Index p = 0; p < n; ++p)
            set.labels.push_back({static_cast<std::size_t>(p % 2), p / 2, 0});
    if (wide) // a condition number above 64 K
        run.c.model.reduction.spectrum(k - n) = R(1) / R(1024);
    const auto& spectrum = run.c.model.reduction.spectrum;
    const R e = scalar_traits<R>::epsilon(), unit = R(64) * whole<R>(k) * e,
            condition = spectrum(k - 1) / spectrum(k - n), repulsion = R(-11) / R(8);
    check((condition > R(64) * whole<R>(k)) == wide, "limits: the condition number");
    // f that is not diagonal inside the spaces, as after an SCF; here far beyond rounding,
    // symmetric, and with both signs on the diagonal and beside it, so that no magnitude can be
    // left out.
    for (auto& set : ref.spins) {
        const R sign(wide ? -1 : 1);
        set.fock(0, 0) -= sign / R(64);
        set.fock(n - 1, n - 1) += sign / R(128);
        set.fock(n - 2, n - 1) += sign / R(32);
        set.fock(n - 1, n - 2) += sign / R(32);
    }
    run.c.problem.nuclear_repulsion = repulsion;
    run.energies.total += repulsion;
    const R tau = *linalg::metric_limit<R>(spectrum, n);
    const Scales<R> scale = scales<R>(ref, run.eri, condition);
    const R theta0 = math::max(unit, R(condition * e)) * scale.largest;
    // The sums over the amplitudes, t from the kept blocks, every order of equal spins.
    R a(0), squares(0), inverses(0);
    const auto add = [&](const R& weight, const R& t, const R& delta) {
        const R inverse = R(1) / math::abs(delta);
        a += weight * (math::abs(t) + theta0 * inverse) * scale.largest;
        squares += weight * t * t;
        inverses += weight * inverse * inverse;
    };
    const auto t = run.amplitudes();
    for (std::size_t b = 0; b < t.amplitudes.size(); ++b) {
        const SpinOrbitals<R>&s = ref.spins[b == 1 ? 1 : 0],
              &u = ref.spins[b == 0 ? 0 : ref.spins.size() - 1];
        const auto& block = t.amplitudes[b];
        const auto [holes, v, holes2, w] = block.extents;
        const auto hole = [&](const auto& set, Index i) -> Index {
            return t.kept == KeptAmplitudes::occupied ? i : set.active[place(i)];
        };
        for (Index y = 0; y < w; ++y)
            for (Index j = 0; j < holes2; ++j)
                for (Index x = 0; x < v; ++x)
                    for (Index i = 0; i < holes; ++i) {
                        const Index p = hole(s, i), q = hole(u, j);
                        if (std::ranges::binary_search(s.frozen, p) ||
                            std::ranges::binary_search(u.frozen, q))
                            continue;
                        const R delta = s.energies(p) + u.energies(q) - s.energies(s.occupied + x) -
                                        u.energies(u.occupied + y);
                        const bool none = p == q || x == y;
                        if (run.closed) {
                            add(R(1), block(i, x, j, y), delta);
                            if (!none)
                                add(R(R(1) / R(2)), R(block(i, x, j, y) - block(i, y, j, x)),
                                    delta);
                        } else if (b == 2) {
                            add(R(1), block(i, x, j, y), delta);
                        } else if (!none) {
                            add(R(R(1) / R(4)), block(i, x, j, y), delta);
                        }
                    }
    }
    if (run.c.common())
        for (const auto& s : ref.spins)
            for (const Index i : s.active)
                for (Index x = s.occupied; x < n; ++x) {
                    const R delta = s.energies(i) - s.energies(x);
                    add(R(1), R(s.fock(i, x) / delta), delta);
                }
    const R amplitudes = scale.factor * a;
    const auto near = [&](const R& own, const R& other, const std::string& what) {
        check(own > R(0) && math::abs(R(own - other)) <= R(4096) * whole<R>(k) * e * own,
              std::string(name) + ": the limit of " + what + " is " + text(other) +
                  " in place of " + text(own));
    };
    near(a, R(scale.single[1] + scale.doubles[1]), "the sum over the amplitudes");
    const auto frobenius = [](const Matrix<R>& m) -> R {
        R sum(0);
        for (Index q = 0; q < m.columns(); ++q)
            for (Index p = 0; p < m.rows(); ++p)
                sum += m(p, q) * m(p, q);
        return math::sqrt(sum);
    };
    for (const Mp2Matrices kind : {unrelaxed, relaxed}) {
        const char* matrix = name_of(kind);
        const std::string what = std::string(matrix) + " ";
        const auto checks = run.one(kind);
        const auto& d = run.d(kind);
        std::array<R, 2> trace{};
        R energy = amplitudes;
        for (std::size_t s = 0; s < d.size(); ++s) {
            const auto& set = ref.spins[s];
            const Matrix<R> size = magnitudes(d[s]), c = magnitudes(set.coefficients),
                            over = product(product(c, size), transposed(c));
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p)
                    trace[s] += unit * over(p, q) * math::abs(run.overlap(p, q));
            trace[s] += tau * frobenius(d[s]);
            near(trace[s], record_of(checks, {"trace", matrix, run.spin(s)}, what).limit,
                 what + "trace");
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p) {
                    energy += unit * size(p, q) * math::abs(set.fock(p, q));
                    if ((p < set.occupied) == (q < set.occupied))
                        energy += size(p, q) *
                                  math::abs(R(set.fock(p, q) - (p == q ? set.energies(p) : R(0))));
                }
            if (kind == relaxed)
                continue;
            near(R(R(8) * theta0 * math::sqrt(squares) * math::sqrt(inverses)),
                 record_of(checks, {"species", matrix, run.spin(s), {}, "within"}, what).limit,
                 "species within");
            if (run.c.common())
                near(R(scale.factor / unit * math::max(unit, R(condition * e))),
                     record_of(checks, {"species", matrix, run.spin(s), {}, "between"}, what).limit,
                     "species between");
        }
        near(energy, record_of(checks, {"energy_one", matrix}, what).limit, what + "energy_one");
        if (kind == unrelaxed)
            for (const char* part : {"occupied", "virtual"})
                near(R(R(4) * amplitudes),
                     record_of(checks, {"theta_trace", "theta", {}, {}, part}, what).limit,
                     "theta_trace");
        if (run.closed)
            trace[1] = trace[0] = trace[0] / R(2);

        const auto found = run.matrices().occupations(d);
        const auto counted = run.matrices().check_occupations(kind, d, found);
        const auto list = [&](const Vector<R>& values, const R& traces, std::string_view spin) {
            R sum(0), square(0);
            for (Index i = 0; i < values.size(); ++i) {
                sum += math::abs(values(i));
                square += values(i) * values(i);
            }
            near(R(unit * sum + tau * math::sqrt(square) + traces),
                 record_of(counted, {"occupations", matrix, spin}, what).limit,
                 what + "occupations");
        };
        list(found.spin_summed, R(trace[0] + trace[1]), "summed");
        for (std::size_t s = 0; s < found.spins.size(); ++s)
            list(found.spins[s], trace[s], run.spin(s));

        const DensityMatrix<R> two = run.two(kind);
        const DensityMatrix<R> one = run.matrices().density_one(d);
        const auto frame = run.matrices().rotate_density(d);
        const auto pairs = run.check_two(kind, two);
        const std::array<Index, 2> electrons{run.c.model.n_alpha, run.c.model.n_beta};
        const auto gamma = [&](std::size_t s, Index p, Index q) -> R {
            return one.block(s == 0 ? 1 : 0)(lower_place(std::max(p, q), std::min(p, q)));
        };
        std::array<Matrix<R>, 2> c;
        for (std::size_t s = 0; s < 2; ++s)
            c[s] = (run.c.common() ? ref.common.coefficients
                                   : ref.spins[run.closed ? 0 : s].coefficients)
                       .clone();
        R terms = math::abs(repulsion), elements(0);
        const auto element = [&](std::size_t s, std::size_t u, Index p, Index q, Index r,
                                 Index v) -> R {
            const Index x = static_cast<Index>(s) * n, y = static_cast<Index>(u) * n;
            return two.element(std::array<Index, 2>{x + p, y + q},
                               std::array<Index, 2>{x + r, y + v});
        };
        for (std::size_t s = 0; s < 2; ++s) {
            const Matrix<R> h = product(transposed(c[s]), product(run.kinetic, c[s]));
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p)
                    terms += math::abs(h(p, q)) * math::abs(gamma(s, p, q));
            for (std::size_t u = 0; u < 2; ++u) {
                const auto g = integrals_over<R>(run.eri, c[s], c[u]);
                const auto integral = [&](Index p, Index r, Index q, Index v) -> const R& {
                    return g[place(p + n * (r + n * (q + n * v)))];
                };
                R largest(0);
                for (Index r = 0; r < n; ++r)
                    for (Index p = 0; p < n; ++p) {
                        R row = whole<R>(electrons[u]) * math::abs(gamma(s, p, r)) +
                                math::abs(frame.spins[run.closed ? 0 : s](p, r));
                        for (Index v = 0; v < n; ++v) {
                            row += math::abs(element(s, u, p, v, r, v));
                            for (Index q = 0; q < n; ++q) {
                                const R x = math::abs(element(s, u, p, q, r, v));
                                elements += x;
                                // Of <PQ||RS> with P, R of s and Q, S of u, and with R, S the other
                                // way round for different spins.
                                terms += x *
                                         math::abs(R(integral(p, r, q, v) -
                                                     (s == u ? integral(p, v, q, r) : R(0)))) /
                                         R(s == u ? 4 : 2);
                            }
                        }
                        largest = math::max(largest, row);
                    }
                if (!run.closed || s == 0)
                    near(R(unit * largest + trace[u]),
                         record_of(pairs,
                                   {"partial_trace", matrix, s == 0 ? "alpha" : "beta",
                                    u == 0 ? "alpha" : "beta"},
                                   what)
                             .limit,
                         what + "partial_trace");
            }
        }
        near(R(energy + unit * terms + theta0 * elements / R(2)),
             record_of(pairs, {"energy_two", matrix}, what).limit, what + "energy_two");
        expect<R>(pairs, {"energy_two", matrix}, true, what); // with the nuclear repulsion
    }
}

// Nothing to divide by: zero limits, exact zeros, and one number beyond them.
template <RealScalar R> void empty_cases(const Files& files) {
    for (const char* name : {"uhf-no-virtual", "rohf-closed-no-virtual"}) { // no gap at all
        Run<R> run(files, name);
        const std::string what = std::string("without a gap, ") + name;
        for (auto& set : run.c.reference.spins)
            for (Index p = 0; p < run.c.model.n; ++p)
                set.labels.push_back({static_cast<std::size_t>(p), 0, 0});
        for (const Mp2Matrices kind : {unrelaxed, relaxed}) {
            const auto checks = run.one(kind);
            require_checks<R>(checks);
            for (const auto& x : checks)
                check(x.value == R(0) && x.limit == R(0), what + ": not exactly zero");
            const auto two = run.check_two(kind, run.two(kind));
            require_checks<R>(two);
            check(two.back().check == "energy_two" && two.back().limit > R(0),
                  what + ": the energy of the determinant");
        }
        const auto checks = run.one(unrelaxed);
        check(std::ranges::count(checks, "between", &Mp2DensityCheck<R>::part) == 0 &&
                  std::ranges::count(checks, "within", &Mp2DensityCheck<R>::part) == 2,
              what + ": the species");
        // One number far below every other, in the only space that there is.
        Index mu = 0;
        while (run.c.reference.spins[0].coefficients(mu, 0) == R(0))
            ++mu;
        run.mp2.theta[0](mu, 0) =
            math::integer_power(R(2), Index(scalar_traits<R>::precision() == 24 ? -100 : -900));
        expect<R>(run.one(unrelaxed), {"theta_trace", "theta", {}, {}, "occupied"}, false, what);
    }
    // Singles alone: every check runs, `between` for the spin that has them.
    for (const auto& [name, spin, other] :
         {std::tuple{"rohf-singles-only", "alpha", "beta"},
          std::tuple{"rohf-no-virtual-residual", "beta", "alpha"}}) {
        Run<R> run(files, name);
        for (const Mp2Matrices kind : {unrelaxed, relaxed}) {
            require_checks<R>(run.one(kind));
            require_checks<R>(run.check_two(kind, run.two(kind)));
        }
        for (auto& set : run.c.reference.spins)
            for (Index p = 0; p < run.c.model.n; ++p)
                set.labels.push_back({0, p, 0});
        const auto checks = run.one(unrelaxed);
        require_checks<R>(checks);
        const auto runs = [&](std::string_view s) {
            return std::ranges::any_of(
                checks, [&](const auto& x) { return x.part == "between" && x.spin == s; });
        };
        check(runs(spin) && !runs(other), std::string(name) + ": the singles of a spin");
        check(run.mp2.sums.magnitudes > R(0), std::string(name) + ": the sums of the singles");
    }
    // No amplitude but gaps: all electrons frozen.
    Run<R> run(files, "uhf-all-frozen");
    for (const auto& x : run.one(unrelaxed))
        check(x.value == R(0) && x.passed(), "all frozen: " + std::string(x.check));
}

// The part of the matrix that real integrals do not see, MPG-EQ-111, and the rule of a state.
template <RealScalar R> void unseen(const Files& files) {
    Run<R> run(files, "uhf-3-2");
    for (const Mp2Matrices kind : {unrelaxed, relaxed}) {
        DensityMatrix<R> two = run.two(kind);
        // The matrix of order one stands for a contraction of a state here, and it is not.
        const auto traced = rdm::partial_trace(two, rdm::RemovedSpin::alpha);
        const R defect = rdm::contraction_defect(traced, run.matrices().density_one(run.d(kind)));
        check(defect > R(1) / R(1000), "the rule of a state holds");
        const Index n = run.c.model.n;
        const auto a = [](Index p, Index r) -> R {
            return p == 0 && r == 3 ? R(1) / R(16) : p == 3 && r == 0 ? R(-1) / R(16) : R(0);
        };
        const auto b = [](Index q, Index s) -> R {
            return q == 1 && s == 4 ? R(1) : q == 4 && s == 1 ? R(-1) : R(0);
        };
        int changed = 0;
        every_element(n, [&](Index k, Index at, Index p, Index q, Index r, Index s) {
            const R x = k == 1 ? R(a(p, r) * b(q, s)) : R(0);
            two.block(k)(at) += x;
            changed += x != R(0);
        });
        check(changed == 2, "an unseen part of two stored elements");
        require_checks<R>(run.check_two(kind, two));
    }
}

// D, D(0) and t smaller by a power of two: every element without the determinant part keeps its
// bits, smaller by the factor. Nothing is left out for its size.
template <RealScalar R> void small_elements(const Files& files) {
    const R factor =
        math::integer_power(R(2), Index(scalar_traits<R>::precision() < 53 ? -40 : -200));
    for (const char* name : {"rhf-core", "uhf-3-2-core", "rohf-residual"}) {
        Run<R> run(files, name);
        const auto m = run.matrices();
        const auto matrices = [&](const R& by) {
            auto t = run.amplitudes();
            for (auto& block : t.amplitudes)
                for (Index i = 0; i < block.values.size(); ++i)
                    block.values(i) *= by;
            std::vector<Matrix<R>> d0, d;
            for (std::size_t s = 0; s < run.relaxed.size(); ++s) {
                d0.push_back(run.mp2.correction[s].clone());
                d.push_back(run.relaxed[s].clone());
                for (Matrix<R>* x : {&d0.back(), &d.back()})
                    for (Index q = 0; q < x->columns(); ++q)
                        for (Index p = 0; p < x->rows(); ++p)
                            (*x)(p, q) *= by;
            }
            const auto from = m.rotate_density(d0), to = m.rotate_density(d);
            DensityMatrix<R> two = m.density_two(from, m.rotate_amplitudes(t));
            Pair<R> out{m.density_one(d), copy(two)};
            m.relax(two, from, to);
            return std::array{std::move(out), Pair<R>{m.density_one(d0), std::move(two)}};
        };
        const auto whole_ones = matrices(R(1)), little = matrices(factor);
        const std::array<Index, 2> filled{run.c.model.n_alpha, run.c.model.n_beta};
        int compared = 0;
        const auto same = [&](const R& a, const R& b) {
            check(b == factor * a, std::string(name) + ": a small element is left out");
            compared += a != R(0);
        };
        for (std::size_t kind = 0; kind < 2; ++kind) {
            const auto &x = whole_ones[kind], &y = little[kind];
            for (const Index k : {0, 1})
                for (Index p = 0; p < run.c.model.n; ++p)
                    for (Index q = 0; q < p; ++q)
                        same(x.one.block(k)(lower_place(p, q)), y.one.block(k)(lower_place(p, q)));
            every_element(run.c.model.n, [&](Index k, Index i, Index p, Index q, Index r, Index s) {
                const auto [a, b] = spins_of[place(k)];
                if (!(p == r && q == s && p < filled[a] && q < filled[b]))
                    same(x.two.block(k)(i), y.two.block(k)(i));
            });
        }
        check(compared > 100, std::string(name) + ": too few elements");
    }
}

// Places with one term alone, an element of t or of D: the same bits as in the source. A relative
// error of a few units of the last place is inside every budget and seen here.
template <RealScalar R> void single_terms(const Files& files) {
    for (const char* name : {"rhf-core", "uhf-3-2-core"}) {
        Run<R> run(files, name);
        const auto t = run.amplitudes();
        const auto d = run.matrices().rotate_density(run.mp2.correction);
        const DensityMatrix<R> two = run.two(unrelaxed);
        const auto set = [&](std::size_t s) -> std::size_t { return run.closed ? 0 : s; };
        const std::array<Index, 2> filled{run.c.model.n_alpha, run.c.model.n_beta};
        const auto hole = [&](std::size_t s, Index i) -> Index { // -1 if frozen
            const auto& active = run.c.reference.spins[set(s)].active;
            const auto at = std::ranges::find(active, i);
            return at == active.end() ? -1 : static_cast<Index>(at - active.begin());
        };
        int amplitudes = 0, elements = 0;
        every_element(run.c.model.n, [&](Index k, Index at, Index p, Index q, Index r, Index s) {
            const auto [a, b] = spins_of[place(k)];
            const R& got = two.block(k)(at);
            const bool holes = p < filled[a] && q < filled[b];
            if (holes && r >= filled[a] && s >= filled[b]) {
                const auto& block = t.amplitudes[run.closed ? 0 : k == 1 ? 2 : a];
                const Index i = hole(a, p), j = hole(b, q), x = r - filled[a], y = s - filled[b];
                const R want = i < 0 || j < 0         ? R(0)
                               : run.closed && k != 1 ? R(block(i, x, j, y) - block(i, y, j, x))
                                                      : block(i, x, j, y);
                check(got == want, std::string(name) + ": an amplitude alone");
                amplitudes += want != R(0);
            } else if (k == 1 && p >= filled[a] && q == s && q < filled[b]) {
                check(got == d.spins[set(a)](p, r), std::string(name) + ": an element of D alone");
                elements += got != R(0);
            } else if (k == 1 && q >= filled[b] && p == r && p < filled[a]) {
                check(got == d.spins[set(b)](q, s), std::string(name) + ": an element of D alone");
                elements += got != R(0);
            }
        });
        check(amplitudes > 10 && elements > 10, std::string(name) + ": too few single terms");
    }
}

// What the caller hands over in another form is refused before anything is read by its numbers, and
// after the refusal it is what it was.
template <RealScalar R> void refused_doubles(const Files& files) {
    const auto copied = [](const std::vector<AmplitudeBlock<R>>& from) {
        std::vector<AmplitudeBlock<R>> out;
        for (const auto& block : from)
            out.push_back({block.extents, block.values.clone()});
        return out;
    };
    for (const char* name : {"rhf-core", "uhf-3-2-core", "rohf-residual"}) {
        Run<R> run(files, name);
        const auto m = run.matrices();
        const auto frame = m.rotate_density(run.mp2.correction);
        auto source = run.amplitudes();
        const auto original = copied(source.amplitudes);
        const auto kept = source.kept;
        auto turned = [&] {
            auto x = run.amplitudes();
            return m.rotate_amplitudes(x);
        }();
        const auto good = copied(turned.blocks);
        const auto refuse = [&](const std::string& what, auto&& change) {
            source.amplitudes = copied(original);
            source.kept = kept;
            change(source.amplitudes, source.kept);
            const auto before = copied(source.amplitudes);
            const KeptAmplitudes form = source.kept;
            reject([&] { (void)m.rotate_amplitudes(source); }, "Inconsistent", internal_error);
            check(source.kept == form && std::ranges::equal(source.amplitudes, before,
                                                            [](const auto& x, const auto& y) {
                                                                return x.extents == y.extents &&
                                                                       same_vector(x.values,
                                                                                   y.values);
                                                            }),
                  std::string(name) + ", " + what + ": changed by a refusal");
            turned.blocks = copied(good);
            turned.kept = kept;
            change(turned.blocks, turned.kept);
            reject([&] { (void)m.density_two(frame, turned); }, "Inconsistent", internal_error);
        };
        for (std::size_t b = 0; b < original.size(); ++b) {
            const Index size = original[b].values.size();
            for (const Index other : {Index{0}, Index{1}, size - 1, size + 1, 2 * size})
                refuse("stored values", [&](auto& x, auto&) { x[b].values = Vector<R>(other); });
            for (std::size_t axis = 0; axis < 4; ++axis) {
                for (const Index step : {-1, 1}) {
                    refuse("extents", [&](auto& x, auto&) { x[b].extents[axis] += step; });
                    refuse("extents with their values", [&](auto& x, auto&) {
                        auto& e = x[b].extents;
                        e[axis] += step;
                        x[b].values = Vector<R>(e[0] * e[1] * e[2] * e[3]);
                    });
                }
                // Products that can be the number of values again: two signs, and 2^62 more, whose
                // multiples leave the type.
                refuse("negative extents", [&](auto& x, auto&) {
                    x[b].extents[axis] *= -1;
                    x[b].extents[(axis + 1) % 4] *= -1;
                });
                refuse("extents beyond the range", [&](auto& x, auto&) {
                    x[b].extents[axis] += std::numeric_limits<Index>::max() / 2 + 1;
                });
            }
            refuse("a moved block", [&](auto& x, auto&) { x[b] = {}; });
        }
        refuse("one block less", [](auto& x, auto&) { x.pop_back(); });
        refuse("no block", [](auto& x, auto&) { x.clear(); });
        refuse("one block more", [](auto& x, auto&) { x.emplace_back(); });
        refuse("none kept", [](auto&, auto& form) { form = KeptAmplitudes::none; });
        refuse("no such form", [](auto&, auto& form) { form = static_cast<KeptAmplitudes>(7); });
        if (run.c.reference.spins[0].frozen.size() > 0)
            refuse("the other form", [](auto&, auto& form) {
                form = form == KeptAmplitudes::active ? KeptAmplitudes::occupied
                                                      : KeptAmplitudes::active;
            });
        source.amplitudes = copied(original);
        source.kept = kept;
        source.spin_summed = !source.spin_summed;
        reject([&] { (void)m.rotate_amplitudes(source); }, "Inconsistent", internal_error);
        check(source.kept == kept && source.amplitudes.size() == original.size(),
              std::string(name) + ": taken in the other spin form");
        source.spin_summed = !source.spin_summed;
        const auto last = m.rotate_amplitudes(source); // and the right ones are taken
        check(source.amplitudes.empty() && last.blocks.size() == original.size(),
              std::string(name) + ": the doubles");
        // The other matrices of the densities, which the checks of order one read.
        const auto refuse_form = [&](auto&& change) {
            Run<R> other(files, name);
            change(other.mp2);
            const auto x = other.matrices();
            const auto refused = [](auto&& f) { reject(f, "Inconsistent", internal_error); };
            refused([&] { (void)x.check_one(other.mp2, other.energies); });
            refused([&] { (void)x.check_one(other.mp2, other.relaxed, other.energies); });
            refused([&] { (void)x.limits(other.mp2, other.relaxed); });
        };
        refuse_form([](auto& x) { x.spin_summed = !x.spin_summed; });
        refuse_form([](auto& x) { x.theta.pop_back(); });
        refuse_form([](auto& x) { x.theta.clear(); });
        refuse_form([](auto& x) { x.theta.emplace_back(); });
        refuse_form([](auto& x) { x.theta.back() = Matrix<R>(); });
        refuse_form(
            [](auto& x) { x.theta[0] = Matrix<R>(x.theta[0].rows() - 1, x.theta[0].columns()); });
        refuse_form(
            [](auto& x) { x.theta[0] = Matrix<R>(x.theta[0].rows(), x.theta[0].columns() + 1); });
        refuse_form([](auto& x) { x.correction.pop_back(); });
    }
}

// No limit is found by a calculation beyond the range: an ordinary run leaves the flag alone.
template <RealScalar R> void no_overflow(const Files& files) {
    const auto clear = [] {
        std::feclearexcept(FE_ALL_EXCEPT);
#if defined(MAHOQC_ENABLE_MPFR)
        mpfr_clear_flags();
#endif
    };
    const auto raised = [] {
        bool any = std::fetestexcept(FE_OVERFLOW) != 0;
#if defined(MAHOQC_ENABLE_MPFR)
        any = any || mpfr_overflow_p() != 0;
#endif
        return any;
    };
    for (const char* name : {"rhf-residual", "uhf-dropped", "rohf-residual", "uhf-no-virtual"}) {
        Run<R> run(files, name);
        auto t = run.amplitudes();
        const auto quiet = [&](const char* step, auto&& f) {
            clear();
            f();
            check(!raised(), std::string(name) + ": the flag of an overflow, " + step);
        };
        quiet("densities", [&] { (void)run.amplitudes(); });
        std::optional<Mp2DensityMatrices<R>> m;
        quiet("constructor",
              [&] { m.emplace(run.c.reference, run.c.problem, run.c.model.reduction); });
        quiet("order one", [&] {
            require_checks<R>(m->check_one(run.mp2, run.energies));
            require_checks<R>(m->check_one(run.mp2, run.relaxed, run.energies));
            (void)m->density_one(run.relaxed);
        });
        // The eigensolver of MPLAPACK itself sets the flag, for every matrix of two rows or more.
        Mp2Occupations<R> found;
        const auto solve = [&] { found = m->occupations(run.relaxed); };
        if (scalar_traits<R>::precision() <= 113)
            quiet("occupations", solve);
        else
            solve();
        quiet("check of the occupations",
              [&] { require_checks<R>(m->check_occupations(relaxed, run.relaxed, found)); });
        quiet("order two", [&] {
            const auto from = m->rotate_density(run.mp2.correction),
                       to = m->rotate_density(run.relaxed);
            DensityMatrix<R> two = m->density_two(from, m->rotate_amplitudes(t));
            m->relax(two, from, to);
            require_checks<R>(
                m->check_two(relaxed, two, to, m->limits(run.mp2, run.relaxed), run.energies)
                    .checks);
        });
    }
    clear();
    // By a function of the library, which no compiler evaluates beforehand or moves.
    Matrix<R> top(1, 1), beyond(1, 1);
    top(0, 0) = scalar_traits<R>::largest();
    linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, R(1), top, top, R(0),
                     beyond);
    check(raised() && !math::is_finite(beyond(0, 0)), "the flag of an overflow is not seen");
    clear();
}

template <RealScalar R> void shapes(const Files& files) {
    Run<R> run(files, "rohf-residual");
    const auto refuse = [](auto&& f) { reject(f, "Inconsistent", internal_error); };
    const auto m = run.matrices();
    std::vector<Matrix<R>> one, small;
    one.push_back(run.relaxed[0].clone());
    small.emplace_back(2, 2);
    small.emplace_back(2, 2);
    for (const auto* d : {&one, &small}) {
        refuse([&] { (void)m.density_one(*d); });
        refuse([&] { (void)m.occupations(*d); });
        refuse([&] { (void)m.check_one(run.mp2, *d, run.energies); });
        refuse([&] { (void)m.limits(run.mp2, *d); });
    }
    const auto frame = m.rotate_density(run.relaxed);
    auto active = posthf::detail::densities<R>(run.c.reference, run.c.problem,
                                               KeptAmplitudes::active, unlimited);
    refuse([&] { (void)m.rotate_amplitudes(active); }); // ROHF needs all occupied orbitals
    check(active.kept == KeptAmplitudes::active && active.amplitudes.size() == 3,
          "active doubles taken by a refusal");
    Mp2FrameAmplitudes<R> unturned{KeptAmplitudes::active, std::move(active.amplitudes)};
    refuse([&] { (void)m.density_two(frame, unturned); });
    unturned.kept = KeptAmplitudes::occupied; // other extents
    refuse([&] { (void)m.density_two(frame, unturned); });
    Mp2Densities<R> none;
    refuse([&] { (void)m.rotate_amplitudes(none); });
    DensityMatrix<R> other(2, run.c.model.n, {1, 1}), order(1, run.c.model.n, {3, 2});
    for (auto* density : {&other, &order}) {
        refuse([&] { m.relax(*density, frame, frame); });
        refuse([&] {
            (void)m.check_two(relaxed, *density, frame, m.limits(run.mp2, run.relaxed),
                              run.energies);
        });
    }
    // The three arguments of the constructor.
    const auto with = [&](auto&& change) {
        auto problem = run.c.problem;
        auto reference = scf_gradient::test::reference_of<R>(run.c.model);
        scf::Orthogonalization<R> reduction;
        reduction.spectrum = run.c.model.reduction.spectrum.clone();
        reduction.x = run.c.model.reduction.x.clone();
        change(problem, reference, reduction);
        refuse([&] { (void)Mp2DensityMatrices<R>(reference, problem, reduction); });
    };
    with([](auto& p, auto&, auto&) { p.eri = p.eri.first(3); });
    with([](auto& p, auto&, auto&) { p.eri_shape[1] = 1; });
    with([&](auto& p, auto&, auto&) { p.overlap = small[0]; });
    with([&](auto& p, auto&, auto&) { p.kinetic = small[0]; });
    with([&](auto& p, auto&, auto&) { p.attraction = small[0]; });
    with([](auto&, auto& r, auto&) { r.spins.pop_back(); });
    with([](auto&, auto& r, auto&) { r.spins.clear(); });
    with([](auto&, auto& r, auto&) { r.spins[1].rotation = Matrix<R>(); });
    with([](auto&, auto& r, auto&) { r.common.coefficients = Matrix<R>(); });
    with([](auto&, auto&, auto& x) { x.x = Matrix<R>(); });
    with([](auto&, auto&, auto& x) { x.spectrum = Vector<R>(2); });
    // No orbital at all, in every part.
    with([&](auto&, auto& r, auto& x) {
        const Index k = run.c.model.k;
        for (auto& s : r.spins) {
            s.coefficients = Matrix<R>(k, 0);
            s.energies = Vector<R>();
            s.fock = Matrix<R>();
            s.rotation = Matrix<R>();
            s.occupied = 0;
            s.frozen.clear();
            s.active.clear();
            s.labels.clear();
        }
        r.common.coefficients = Matrix<R>(k, 0);
        x.x = Matrix<R>(k, 0);
    });
}

// The plan by hand and beyond the range.
inline void plans() {
    using posthf::detail::plan_order_two, posthf::detail::SpinCounts;
    const auto expect_plan = [](Index k, Index n, std::vector<SpinCounts> spins,
                                KeptAmplitudes kept, std::array<Index, 3> want) {
        const auto p = plan_order_two(k, n, spins, kept, 1);
        check(p.amplitude_bytes == want[0] && p.density_bytes == want[1] && p.peak_bytes == want[2],
              "plan of order two: " + std::to_string(p.amplitude_bytes) + " " +
                  std::to_string(p.density_bytes) + " " + std::to_string(p.peak_bytes));
    };
    using enum KeptAmplitudes;
    // n = 4: 21 + 136 + 21. K = 5: 125 + 100.
    expect_plan(5, 4, {{2, 1, 2}}, active, {4, 178, 178 + 225});
    // x = 4 * 4: more than K^3 + n K^2 = 1024 with two spins of eight orbitals: 768.
    expect_plan(8, 8, {{4, 4, 4}, {4, 3, 4}}, occupied, {768, 28 * 29 + 64 * 65 / 2, 2892 + 1024});
    expect_plan(8, 8, {{4, 4, 4}, {4, 4, 4}}, active, {768, 2892, 2892 + 1024});
    // The amplitudes are the larger part: x = 36, 3 * 1296 against 2 * 1728.
    expect_plan(12, 12, {{6, 6, 6}, {6, 6, 6}}, occupied, {3888, 14862, 14862 + 3888});
    expect_plan(3, 3, {{3, 3, 0}}, active, {0, 57, 57 + 54});
    expect_plan(3, 3, {{0, 0, 3}, {0, 0, 3}}, occupied, {0, 57, 57 + 54});
    const Index huge = std::numeric_limits<Index>::max() / 2;
    const std::vector<SpinCounts> normal{{2, 2, 2}}, wide{{huge, huge, huge}};
    reject([&] { plan_order_two(4, 4, wide, active, 1); }, "out of range", unsupported);
    reject([&] { plan_order_two(huge, 4, normal, active, 1); }, "out of range", unsupported);
    reject([&] { plan_order_two(4, huge, normal, active, 1); }, "", unsupported);
    reject([&] { plan_order_two(4, 100000, normal, active, 1); }, "", unsupported);
    reject([&] { plan_order_two(4, 4, normal, active, huge / 100); }, "out of range", unsupported);
    check(order_two_amplitudes(scf::Method::rohf) == occupied &&
              order_two_amplitudes(scf::Method::rhf) == active &&
              order_two_amplitudes(scf::Method::uhf) == active,
          "what a run with order two keeps");
}

template <RealScalar R> void scales_of_checks(const Files& files) {
    for (const char* name : {"rhf-residual", "uhf-3-2-core", "uhf-dropped", "rohf-residual"})
        for (const bool wide : {false, true})
            limits_by_formula<R>(files, name, wide);
}

template <RealScalar R> void limits(const Files& files) {
    rule<R>();
    empty_cases<R>(files);
    unseen<R>(files);
    small_elements<R>(files);
    single_terms<R>(files);
    shapes<R>(files);
    refused_doubles<R>(files);
    no_overflow<R>(files);
}

} // namespace mahoqc::posthf::test

#endif

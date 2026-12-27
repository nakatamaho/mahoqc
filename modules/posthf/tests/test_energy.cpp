#include "builder_check.hpp"
#include "energy.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/posthf/spin_reference.hpp"
#include <cstring>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using namespace mahoqc::posthf::detail;
using linalg::Matrix;
using linalg::Vector;
using enum ErrorKind;
void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}
template <class F> void reject(F f, const char* why, ErrorKind kind = numerical_failure) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && (kind != numerical_failure || e.location().empty()) &&
                  (kind != invalid_input || e.location() == "mp2.frozen_core") &&
                  std::string_view(e.what()).find(why) != std::string_view::npos,
              e.what());
        return;
    }
    throw std::runtime_error(std::string("missing refusal: ") + why);
}
template <RealScalar R> Matrix<R> eye(Index n) {
    Matrix<R> a(n, n);
    for (Index i = 0; i < n; ++i)
        a(i, i) = 1;
    return a;
}

template <RealScalar R> struct Model {
    Index n;
    Matrix<R> s, h, v;
    std::vector<R> eri;
    scf::ScfOptions<R> options = scf::default_options<R>();
    scf::ScfResult<R> state{};
    scf::ScfProblem<R> problem;
    Model(Index k, Index a, Index b, bool uhf = false)
        : n(k), s(eye<R>(k)), h(k, k), v(k, k), eri(static_cast<std::size_t>(k * k * k * k)),
          problem{s, h, v, eri, {k, k, k, k}, a, b, 0} {
        state.n_alpha = a;
        state.n_beta = b;
        state.cutoff = options.overlap_eigenvalue;
        state.overlap_eigenvalues = Vector<R>(k);
        state.orbital_energies = Vector<R>(k);
        state.coefficients = eye<R>(n);
        state.density = Matrix<R>(n, n);
        state.history = {{1, 0, std::nullopt, 0}, {2, 0, R(0), 0}};
        if (uhf) {
            options.method = scf::Method::uhf;
            state.unrestricted.emplace(Matrix<R>(n, n), Matrix<R>(n, n), eye<R>(n), Vector<R>(n),
                                       R(0));
        }
        for (Index i = 0; i < k; ++i) {
            state.overlap_eigenvalues(i) = 1;
            state.density(i, i) = R(int(i < a) + int(i < b));
            if (uhf) {
                state.unrestricted->density_alpha(i, i) = R(int(i < a));
                state.unrestricted->density_beta(i, i) = R(int(i < b));
            }
            level(i, R(int(i)));
        }
    }
    void level(Index i, const R& x) {
        h(i, i) = state.orbital_energies(i) = x;
        if (state.unrestricted)
            state.unrestricted->orbital_energies_beta(i) = x;
    }
    void pair(Index i, Index a, Index j, Index b, const R& x) {
        for (int t = 0; t < 2; ++t) {
            for (int u = 0; u < 2; ++u) {
                eri[static_cast<std::size_t>(i + n * (a + n * (j + n * b)))] =
                    eri[static_cast<std::size_t>(j + n * (b + n * (i + n * a)))] = x;
                std::swap(i, a);
            }
            std::swap(j, b);
        }
    }
    Mp2Reference<R> ref() const { return {problem, state, options}; }
    Mp2Result<R> run(Index core = 0) const { return test::with_builder(ref(), {core}); }
};

template <RealScalar R> void rotate(Matrix<R>& c, Index p, Index q, int sign = 1) {
    for (Index i = 0; i < c.rows(); ++i) {
        const R a = c(i, p), b = c(i, q);
        c(i, p) = (R(3) * a + R(4 * sign) * b) / R(5);
        c(i, q) = (R(3) * b - R(4 * sign) * a) / R(5);
    }
}

template <RealScalar R> R ceiling() {
    const long bits = scalar_traits<R>::precision();
    return parse_decimal<R>(bits == 24 ? "1e-5" : bits == 53 ? "2e-14" : bits == 113 ? "2e-32"
                                           : bits == 256 ? "2e-75" : "2e-152");
}

// Exact binary transcript for the rational audit, including MPFR.
template <RealScalar R> void record(R value) {
    check(value <= 0 && value > -1, "component range");
    value = -value;
    std::cout << ' ';
    do {
        value *= R(2);
        const int bit = value >= 1;
        std::cout << bit;
        value -= R(bit);
    } while (value != 0);
}

template <RealScalar R> void confirmation() {
    const R u = scalar_traits<R>::epsilon() / R(2), d = R(8) * math::sqrt<R>(R(2) * u);
    for (int spectator : {0, 1})
        for (int factor : {0, 1, 5}) {
            Model<R> m(2 + spectator, 1, 1);
            const R gap = factor ? R(d * R(factor) / R(4)) : R(R(5) / R(8));
            const R x = (factor ? gap : R(1)) / R(256);
            m.level(1, gap);
            m.h(1, 1) += x;
            m.pair(0, 1, 0, 1, x);
            if (spectator)
                m.level(2, R(1000));
            const R defect = math::abs(R((m.h(1, 1) - x) - gap));
            const R gate = math::max<R>(d * R(spectator ? 1000 : 1), R(4) * defect);
            const bool pass = factor ? factor == 5 && !spectator
                                     : !spectator || scalar_traits<R>::precision() != 24;
            check((gap > gate) == pass && (gap > math::max<R>(d, R(4) * defect)) == (factor != 1),
                  "confirmation prediction");
            std::cout << "confirm " << scalar_traits<R>::precision() << ' ' << spectator << ' '
                      << factor << ' ' << pass << ' ' << (factor != 1);
            if (!pass) {
                reject([&] { m.run(); }, "alpha reference gap=");
            } else {
                const auto r = m.run();
                const R expected = factor ? R(-gap / R(131072)) : R(-R(1) / R(81920));
                const R bound = -R(3) * u * expected;
                check(r.canonical_defect == defect && r.gap == gate && r.alpha_alpha == 0 &&
                          r.beta_beta == 0 && math::abs(R(r.opposite_spin - expected)) <= bound &&
                          bound <= ceiling<R>() * R(9) / R(10), "confirmation response");
                record<R>(-gap);
                record(r.opposite_spin);
            }
            std::cout << '\n';
        }
}

template <RealScalar R> void determinant() {
    // Signed bit-string solve, tools/reference/mp2-test-values.py. The beta
    // virtual rotation changes neither occupied minors nor number operators.
    Model<R> m(5, 3, 2, true);
    int p = 0;
    for (int x : {-3, -1, 0, 2, 2})
        m.level(p++, R(x));
    m.pair(0, 3, 1, 4, R(5) / R(32));
    m.pair(0, 4, 1, 3, R(2) / R(32));
    m.pair(0, 3, 2, 4, R(3) / R(32));
    m.pair(0, 2, 1, 4, R(7) / R(32));
    m.pair(1, 3, 2, 4, R(1) / R(32));
    auto& u = m.state.unrestricted.value();
    rotate(u.coefficients_beta, 3, 4);
    m.state.total = m.state.one_electron = -8;
    for (auto& row : m.state.history)
        row.total_energy = m.state.total;
    auto verify = [](const Mp2Result<R>& r, int frozen, bool swap = false) {
        // Exact signed-action tuples, checked mechanically by mp2-test-values.py.
        constexpr int response[2][6] = {{-731, 286720, -223, 24576, -7099, 430080},
                                        {-1, 5120, 0, 1, -1, 5120}};
        const auto& q = response[frozen];
        std::cout << "det " << scalar_traits<R>::precision() << ' ' << frozen << ' ' << swap;
        auto component = [&](R actual, int i, int cap, const char* name) {
            const R target = R(q[i]) / R(q[i + 1]);
            // C-05: absolute product-sum caps in millihartree, including
            // propagation through exchange, quotient, both sums and conversion.
            const R bound = R(27 * (frozen ? 1 : cap)) * scalar_traits<R>::epsilon() / R(2000);
            check((q[i] ? math::abs(R(actual - target)) <= bound : actual == 0) &&
                      bound <= ceiling<R>() * R(9) / R(10), name);
            record(actual);
        };
        component(swap ? r.beta_beta : r.alpha_alpha, 0, 10, "determinant AA");
        component(swap ? r.alpha_alpha : r.beta_beta, 2, 30, "determinant BB");
        component(r.opposite_spin, 4, 40, "determinant OS");
        std::cout << '\n';
        check(r.same_spin == r.alpha_alpha + r.beta_beta &&
                  r.correlation == r.same_spin + r.opposite_spin && r.total == R(-8) + r.correlation,
              "unequal UHF totals");
    };
    verify(m.run(), 0);
    verify(m.run(1), 1);
    // Reverse an orbital phase and permute nondegenerate holes with
    // their energies. Frozen selections use energy, not input order.
    m.state.coefficients(0, 0) = -1;
    for (Index i = 0; i < 5; ++i)
        std::swap(m.state.coefficients(i, 0), m.state.coefficients(i, 2));
    std::swap(m.state.orbital_energies(0), m.state.orbital_energies(2));
    const auto permuted = m.run(1);
    check(permuted.alpha.frozen == std::vector<Index>{2} &&
              permuted.beta.frozen == std::vector<Index>{0},
          "independent spin selections");
    verify(permuted, 1);
    std::swap(m.state.orbital_energies, u.orbital_energies_beta);
    std::swap(m.state.n_alpha, m.state.n_beta);
    std::swap(m.problem.n_alpha, m.problem.n_beta);
    std::swap(u.density_alpha, u.density_beta);
    std::swap(m.state.coefficients, u.coefficients_beta);
    verify(m.run(), 0, true);
}

template <RealScalar R> void calibration(bool hold) {
    const long bits = scalar_traits<R>::precision();

    const R d = R(8) * math::sqrt(scalar_traits<R>::epsilon());
    int passed = 0, refused = 0, local = 0;
    R worst = 0;
    for (int spectator : {0, 1})
        for (int factor : hold ? std::vector<int>{0, 3, 12} : std::vector<int>{0, 2, 4, 8}) {
            Model<R> m(2 + spectator, 1, 1);
            const R gap = factor ? R(d * R(factor) / R(4)) : R(R(hold ? 3 : 2) / R(4));
            const R divisor = hold ? 128 : 64;
            const R x = (factor ? gap : R(1)) / divisor;
            m.level(1, gap);
            m.h(1, 1) += x;
            m.pair(0, 1, 0, 1, x);
            if (spectator)
                m.level(2, R(1000));
            const R defect = math::abs(R((m.h(1, 1) - x) - gap));
            const R bound = math::max<R>(d, R(4) * defect);
            if (gap > bound)
                ++local;
            if (gap <= math::max<R>(d * R(spectator ? 1000 : 1), R(4) * defect)) {
                reject([&] { m.run(); }, "reference gap");
                ++refused;
                continue;
            }
            const auto r = m.run();
            ++passed;
            // Identity slices and all dots exact. Near ties cancel one gap;
            // ordinary gaps leave one division. Two rounded operations plus
            // rounded oracle and subtraction fit eight spacings of the value.
            const R expected = -(factor ? gap : R(R(1) / gap)) / (R(2) * divisor * divisor);
            const R error = math::abs(R(r.opposite_spin - expected));
            worst = math::max(worst, error);
            check(r.canonical_defect == defect && r.same_spin == 0 &&
                      error <= R(8) * scalar_traits<R>::epsilon() * math::abs(expected) &&
                      error <= ceiling<R>() * R(9) / R(10),
                  "calibration");
        }
    for (int reciprocal : {0, 1}) {
        Model<R> m(2, 1, 1);
        R exponent = hold ? 256 : 64;
        if (reciprocal)
            exponent = R(1) / exponent;
        const R t = R(2) * math::sqrt(exponent) / (R(1) + exponent), s = t * math::sqrt(t),
                z = math::sqrt<R>(R(1) - s * s);
        m.s(0, 1) = m.s(1, 0) = s;
        m.state.coefficients(0, 1) = -s / z;
        m.state.coefficients(1, 1) = R(1) / z;
        m.h(1, 1) = z * z;
        m.state.overlap_eigenvalues(0) = R(1) - s;
        m.state.overlap_eigenvalues(1) = R(1) + s;
        check(m.run().correlation == 0, "Gaussian metric control");
        ++passed;
    }
    symmetry::Adaptation<R> a;
    symmetry::SpeciesSet<R> cat;
    const int order = hold ? 4 : 2;
    a.class_sizes.assign(static_cast<std::size_t>(order), 1);
    for (int t = 0; t < order; ++t) {
        symmetry::Member<R> unit;
        unit.degree = 1;
        for (int c = 0; c < order; ++c)
            unit.characters.push_back({R(((t & c) == 1 || (t & c) == 2) ? -1 : 1)});
        a.blocks.push_back({"", 1, 1, t, false, symmetry::FiniteSpecies{cat.species.size()}});
        cat.species.push_back({"", 1, {unit}});
    }
    Ranks<R> ranks(&a, &cat);
    const std::size_t sign = cat.species.size() - 1;
    check(ranks({0, sign, 0, sign}) == 1 && ranks({0, 0, 0, sign}) == 0, "exact character ranks");
    std::cout << bits << " hold=" << hold << " pass=" << passed << " gap=" << refused
              << " local_gap_pass=" << local << " ranks=2 max=" << format_decimal(worst) << '\n';
}

template <RealScalar R> void spin_gates() {
    const R g = R(8) * math::sqrt(scalar_traits<R>::epsilon());
    for (int side : {-1, 0, 1}) {
        const R t = side ? math::adjacent(g, side > 0) : g;
        Model<R> m(3, 2, 2, true);
        m.level(0, R(-1));
        m.level(1, R(0));
        m.level(2, t);
        // Shift only alpha's reported virtual. Its defect cannot set the gate.
        m.state.orbital_energies(2) += g / R(8);
        if (side > 0) {
            const auto r = m.run(2);
            check(r.beta.gap == t && r.gap == g, "resolved beta reference");
        } else {
            reject([&] { m.run(); }, "beta reference gap=");
            reject([&] { m.run(2); }, "beta reference gap=");
            m.level(0, R(0));
            reject([&] { m.run(1); }, "beta reference gap=");
        }
        m.level(0, -t);
        m.level(2, R(1));
        m.state.orbital_energies(0) -= g / R(8);
        if (side > 0) {
            const auto r = m.run(1);
            check(r.beta.freeze_gap == t && r.alpha.freeze_gap > g && r.gap == g,
                  "resolved beta cut");
        } else
            reject([&] { m.run(1); }, "beta frozen boundary 1 gap=", invalid_input);
    }
    for (bool alpha : {true, false}) {
        Model<R> m(2, 1, 1, true);
        auto& e = alpha ? m.state.orbital_energies : m.state.unrestricted->orbital_energies_beta;
        e(0) = R(1) / R(8);
        const auto r = m.run();
        check(r.canonical_defect == e(0) && r.gap == R(1) / R(2) &&
                  r.denominator == R(2) * r.gap, "spin maximum and streamed denominator");
        m.level(1, R(5) / R(8));
        reject([&] { m.run(); }, alpha ? "alpha reference gap=" : "beta reference gap=");
    }
    const auto defaults = scf::default_options<R>();
    for (int tight : {0, 1}) {
        Model<R> m(2, 1, 1, true);
        m.options.energy_change = defaults.energy_change * R(tight ? 1 : 4) / R(2);
        m.options.orbital_gradient = defaults.orbital_gradient * R(tight ? 4 : 1) / R(2);
        const R energy = defaults.energy_change / R(tight ? 2 : 1);
        const R gradient = defaults.orbital_gradient / R(tight ? 1 : 2);
        auto& row = m.state.history.back();
        row.energy_change = -math::adjacent(energy, false);
        row.max_residual = math::adjacent(gradient, false);
        const auto r = m.run();
        check(r.energy_change == energy && r.orbital_gradient == gradient, "effective minima");
        row.energy_change = -energy;
        reject([&] { m.run(); }, "achieved energy");
        row.energy_change = R(0);
        row.max_residual = gradient;
        reject([&] { m.run(); }, "achieved orbital");
    }
}

template <RealScalar R> void analytic() {
    Model<R> ss(4, 2, 0, true);
    ss.pair(0, 2, 1, 3, R(3) / R(8));
    for (int exchange : {3, 1}) {
        ss.pair(0, 3, 1, 2, R(exchange) / R(8));
        const auto r = ss.run();
        const R expected = exchange == 3 ? R(0) : R(-R(1) / R(64));
        check(r.alpha_alpha == expected && r.beta_beta == 0 && r.opposite_spin == 0 &&
                  r.same_spin == expected && r.correlation == expected,
              exchange == 3 ? "exact exchange cancellation" : "unique alpha double");
    }
    Model<R> os(3, 2, 1, true);
    os.level(2, R(5) / R(2));
    os.pair(1, 2, 0, 2, R(1) / R(4));
    auto& b = os.state.unrestricted.value();
    std::swap(b.orbital_energies_beta(1), b.orbital_energies_beta(2));
    for (Index i = 0; i < 3; ++i)
        std::swap(b.coefficients_beta(i, 1), b.coefficients_beta(i, 2));
    const auto r = os.run();
    check(r.alpha_alpha == 0 && r.beta_beta == 0 && r.same_spin == 0 &&
              r.opposite_spin == -R(1) / R(64) && r.correlation == r.opposite_spin,
          "unlike gaps 3/2 and 5/2");
}

template <RealScalar R> void compensation() {
    // Only diagonal transitions: one hole with nine particles, then nine
    // holes with one particle. Eight increments of one quarter ulp each.
    const long p = scalar_traits<R>::precision();
    R tiny = 1;
    for (long bit = 0; bit < (p + 2) / 2; ++bit)
        tiny /= R(2);
    for (int holes : {1, 9}) {
        Model<R> m(10, holes, holes);
        for (Index i = 0; i < 10; ++i)
            m.level(i, R(i < holes ? 0 : 1));
        for (Index k = 0; k < 9; ++k) {
            const Index i = holes == 1 ? 0 : k, a = holes == 1 ? k + 1 : 9;
            const R x = k ? tiny : R(1);
            if (k && p % 2 == 0)
                m.level(holes == 1 ? a : i, R(1) / R(2));
            m.pair(i, a, i, a, x);
            m.h(a, a) += x;
        }
        const auto r = m.run();
        check(r.opposite_spin == -R(1) / R(2) - scalar_traits<R>::epsilon(),
              holes == 1 ? "within-hole compensation" : "merged-hole compensation");
    }
}

template <RealScalar R> void gates() {
    Model<R> m(4, 2, 2);
    const auto defaults = m.run();
    for (auto [a, b] : std::array<std::pair<int, int>, 3>{{{0, 0}, {1, 0}, {2, 2}}}) {
        Model<R> empty(2, a, b, true);
        auto r = empty.run();
        check(!r.candidates && !r.denominator && r.total == 0, "empty double space");
    }
    check(m.run(2).total == 0 && !m.run(2).denominator, "full freeze");
    reject([&] { m.run(3); }, "frozen count", invalid_input);
    m.level(0, R(1));
    reject([&] { m.run(1); }, "frozen boundary", invalid_input);
    m.level(1, R(0));
    check(m.run(1).alpha.frozen == std::vector<Index>{1}, "energy selection");
    m.level(2, R(-1));
    reject([&] { m.run(1); }, "reference gap");
    m.level(2, R(2));
    m.level(0, R(1));
    const R g = defaults.gap;
    auto around = [](const R& x, int side) -> R { return side ? math::adjacent(x, side > 0) : x; };
    for (int side : {-1, 0, 1}) {
        auto& row = m.state.history.back();
        row.energy_change = -around(defaults.energy_change, side);
        if (side < 0)
            m.run();
        else
            reject([&] { m.run(); }, "achieved energy");
        row.energy_change = R(0);
        row.max_residual = around(defaults.orbital_gradient, side);
        if (side < 0)
            m.run();
        else
            reject([&] { m.run(); }, "achieved orbital");
        row.max_residual = 0;
        m.level(0, around(g, side));
        if (side > 0)
            m.run(1);
        else
            reject([&] { m.run(1); }, "frozen boundary", invalid_input);
        m.level(0, R(-1));
        m.level(2, around(g, side));
        if (side > 0)
            m.run();
        else
            reject([&] { m.run(); }, "reference gap");
        m.level(2, R(2));
        // Canonical defect dominates the global resolution here. Change
        // only the AO Hamiltonian of the zero-energy occupied column.
        const R defect = R(1) / R(8);
        m.h(1, 1) = defect;
        m.level(2, around(R(4) * defect, side));
        if (side > 0)
            check(m.run().canonical_defect == defect, "defect-dominated gap");
        else
            reject([&] { m.run(); }, "reference gap");
        m.h(1, 1) = 0;
        m.level(2, R(2));
        // Four equal off-diagonals give an exactly representable norm.
        m.s(0, 1) = m.s(1, 0) = m.s(2, 3) = m.s(3, 2) = around(defaults.metric, side) / R(2);
        if (side <= 0)
            m.run();
        else
            reject([&] { m.run(); }, "metric");
        // An ill-conditioned overlap: 8 e (2^16)^(1/2), sixteen times the gate for four functions.
        m.state.overlap_eigenvalues(0) = R(1) / R(65536);
        const R wide = R(2048) * scalar_traits<R>::epsilon();
        m.s(0, 1) = m.s(1, 0) = m.s(2, 3) = m.s(3, 2) = around(wide, side) / R(2);
        if (side <= 0)
            check(m.run().metric == wide, "metric limit with the condition number");
        else
            reject([&] { m.run(); }, "metric");
        // No retained eigenvalue lies below the cutoff.
        m.state.overlap_eigenvalues(0) = m.state.cutoff / R(2);
        reject([&] { m.run(); }, "no metric limit");
        m.state.overlap_eigenvalues(0) = 1;
        m.s(0, 1) = m.s(1, 0) = m.s(2, 3) = m.s(3, 2) = 0;
        auto term = [&]() -> R {
            return contribution<R>(around(g, side), around(g, side), R(2) * g, R(0), nullptr,
                                   Task::ab, 0, 2, 1, 3);
        };
        if (side > 0)
            check(term() == 0, "zero numerator");
        else
            reject(term, "denominator");
    }
    m.options.energy_change = m.options.orbital_gradient = R(1) / R(10);
    m.run();
    // ROHF is accepted since M10 (test_rohf.cpp), but not with the record of another method.
    m.options.method = scf::Method::rohf;
    reject([&] { m.run(); }, "Inconsistent", internal_error);
}

template <RealScalar R> void range() {
    auto term = [](R x, R gap, const R* exchange = nullptr) {
        return contribution<R>(gap, gap, R(0), x, exchange, Task::aa, 0, 1, 2, 3);
    };
    const R tiny = math::adjacent(R(0), true), x = math::sqrt(tiny);
    const R infinity = math::adjacent(scalar_traits<R>::largest(), true);
    check(term(x, R(1) / R(2)) == -tiny && term(x, R(1), &x) == 0, "subnormal and cancellation");
    reject([&] { term(0, scalar_traits<R>::largest()); }, "nonfinite denominator");
    reject([&] { term(0, infinity - infinity); }, "nonfinite denominator");
    check(tiny * tiny == 0 && x * x != 0 && x * x / R(4) == 0, "planted losses");
    check(term(tiny, 1) == 0 && term(-tiny, 1) == 0, "a lost square counts as zero");
    check(term(x, 2) == 0, "a lost quotient counts as zero");
    reject([&] { term(scalar_traits<R>::largest(), 1); },
           "square range failure AA (i,a,j,b)=0,1,2,3");
    reject([&] { term(infinity, 1); }, "square range failure");
    reject([&] { term(infinity - infinity, 1); }, "square range failure");
    reject([&] { term(R(2), tiny); }, "quotient range failure AA (i,a,j,b)=0,1,2,3");
    // Through the whole calculation: one ordinary double, and others whose square is lost.
    const auto energies = [&](const R& other) {
        Model<R> three(3, 1, 1);
        three.pair(0, 1, 0, 1, R(1) / R(64));
        three.h(1, 1) += R(1) / R(64);
        three.pair(0, 1, 0, 2, other);
        three.pair(0, 2, 0, 2, other);
        // Half of the smallest number, in the checks of the reference only.
        three.state.density(1, 2) = three.state.density(2, 1) = other;
        check(make_spin_reference(three.ref()).spins[0].density(1, 2) == 0,
              "half of the density counts as zero");
        return three.run();
    };
    const Mp2Result<R> plain = energies(R(0)), lost = energies(tiny);
    check(plain.opposite_spin == -R(1) / R(8192) && lost.opposite_spin == plain.opposite_spin &&
              lost.same_spin == 0 && lost.total == plain.total && lost.gap == plain.gap,
          "energy with lost squares");
    Model<R> alone(2, 1, 1);
    alone.pair(0, 1, 0, 1, tiny);
    const Mp2Result<R> zero = alone.run();
    check(zero.correlation == 0 && zero.total == 0 && zero.denominator,
          "nothing but a lost square");
    Model<R> m(2, 1, 1);
    m.eri[0] = infinity;
    reject([&] { m.run(1); }, "nonfinite AO");
    m.eri[0] = 0;
    for (const R& bad : {infinity, R(infinity - infinity)}) {
        m.state.density(0, 1) = m.state.density(1, 0) = bad;
        reject([&] { m.run(); }, "MP2 nonfinite density");
    }
    m.state.density(0, 1) = m.state.density(1, 0) = 0;
    m.state.orbital_energies(0) = infinity - infinity;
    reject([&] { m.run(); }, "orbital energy");
}

template <RealScalar R> bool same(const R& x, const R& y) {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<R, MultiPrecision>)
        return x == y && mpfr_signbit(x.get_mpfr_t()) == mpfr_signbit(y.get_mpfr_t()) &&
               mpfr_get_prec(x.get_mpfr_t()) == mpfr_get_prec(y.get_mpfr_t());
#endif
    return std::memcmp(&x, &y, sizeof(R)) == 0;
}

template <RealScalar R> void fragments(bool uhf) {
    Model<R> pair(8, 4, 4, uhf), single(4, 2, 2, uhf);
    auto fill = [](Model<R>& m, Index i, Index a) {
        m.level(i, R(-2));
        m.level(i + 1, R(-1));
        m.level(a, R(1));
        m.level(a + 1, R(1));
        m.pair(i, a, i + 1, a + 1, R(5) / R(32));
        m.pair(i, a + 1, i + 1, a, R(1) / R(16));
        m.pair(i + 1, a + 1, i + 1, a + 1, R(1) / R(8));
        m.h(a + 1, a + 1) += R(1) / R(8);
    };
    fill(pair, 0, 4);
    fill(pair, 2, 6);
    fill(single, 0, 2);
    // Each filled fragment has four electrons and no occupied ERIs.
    for (auto* model : {&pair, &single}) {
        model->state.total = model->state.one_electron = model == &pair ? R(-12) : R(-6);
        for (auto& row : model->state.history)
            row.total_energy = model->state.total;
    }
    if (uhf) {
        Model<R> restricted(4, 2, 2);
        fill(restricted, 0, 2);
        restricted.state.total = restricted.state.one_electron = -6;
        for (auto& row : restricted.state.history)
            row.total_energy = restricted.state.total;
        const auto a = restricted.run(), b = single.run();
        check(a.alpha_alpha == b.alpha_alpha && a.beta_beta == b.beta_beta &&
                  a.opposite_spin == b.opposite_spin && a.same_spin == b.same_spin &&
                  a.correlation == b.correlation && a.total == b.total, "equal-frame RHF/UHF");
    }
    for (int frozen : {0, 1}) {
        const Mp2Result<R> one = single.run(frozen), both = pair.run(2 * frozen);
        check(both.alpha_alpha == R(2) * one.alpha_alpha &&
                  both.beta_beta == R(2) * one.beta_beta &&
                  both.opposite_spin == R(2) * one.opposite_spin && both.total == R(2) * one.total,
              "direct sum");
        auto& c = pair.state.coefficients;
        rotate(c, 1, 3);
        rotate(c, 4, 6);
        const Mp2Result<R> rotated = pair.run(2 * frozen);
        const R tol = allowance<R>(8);
        check(math::abs(R(rotated.total - both.total)) <= tol &&
                  math::abs(R(rotated.alpha_alpha - both.alpha_alpha)) <= tol &&
                  math::abs(R(rotated.beta_beta - both.beta_beta)) <= tol &&
                  math::abs(R(rotated.opposite_spin - both.opposite_spin)) <= tol,
              "delocalized partners");
        c = eye<R>(8);
    }
    // If both low levels belong to the left fragment, a global count
    // cannot implement the desired one-per-fragment projection.
    pair.level(2, R(0));
    pair.level(3, R(0));
    check(pair.run(2).alpha.frozen == std::vector<Index>{0, 1}, "incompatible global freeze");
    pair.level(2, R(-2));
    pair.level(3, R(-1));
    const auto dense = pair.run();
    check(dense.alpha_alpha == dense.beta_beta && dense.alpha_alpha < 0 &&
              dense.same_spin == R(2) * dense.alpha_alpha &&
              dense.correlation == dense.same_spin + dense.opposite_spin &&
              dense.total == pair.state.total + dense.correlation,
          "paired spin reduction");
    symmetry::Adaptation<R> a;
    symmetry::SpeciesSet<R> cat;
    a.frame = eye<R>(8);
    a.retained = Matrix<R>(8, 8);
    auto sign = eye<R>(8);
    a.class_sizes = {1, 1};
    for (int t : {0, 1}) {
        symmetry::Member<R> member;
        member.degree = 1;
        member.characters = {{1}, {R(1 - 2 * t)}};
        a.blocks.push_back({"", 1, 4, 4 * t, false, symmetry::FiniteSpecies{cat.species.size()}});
        cat.species.push_back({"", 1, {member}});
    }
    for (Index i = 0; i < 8; ++i) {
        const Index t = i / 2 % 2, copy = i % 2 + 2 * (i / 4);
        a.retained(i, 4 * t + copy) = 1;
        if (t)
            sign(i, i) = -1;
        pair.state.labels[0].push_back({static_cast<std::size_t>(t), copy, 0});
    }
    if (uhf)
        pair.state.labels[1] = pair.state.labels[0];
    a.coefficients = a.retained.clone();
    a.checks.emplace_back(std::move(sign), 1);
    scf::Blocking<R> blocking;
    pair.options.prepare = [&](auto&) -> const scf::Blocking<R>& { return blocking; };
    auto ref = pair.ref();
    ref.adapted = &a;
    ref.catalogue = &cat;
    const auto full = mp2(ref);
    check(full.total == dense.total && full.candidates == 16 && full.forbidden == 8 &&
              full.plan.batch_width == 2,
          "sign mask");
    for (Index w : {1, 2}) {
        using Key = std::tuple<Task, Index, Index, Index, Index>;
        std::set<Key> expected, actual, prefix;
        std::array<Index, 5> entries{}, measured{}, edges{};
        Index eligible = 0;
        for (Task task : {Task::aa, Task::bb, Task::ab}) {
            if (!uhf && task == Task::bb)
                continue;
            for (Index i = 0; i < 4; ++i)
                for (Index j = 0; j < 4; ++j)
                    for (Index x = 4; x < 8; ++x)
                        for (Index y = 4; y < 8; ++y) {
                            if (task != Task::ab && (i >= j || x >= y))
                                continue;
                            ++eligible;
                            if (((i ^ j ^ x ^ y) & 2) != 0)
                                continue;
                            expected.emplace(task, i, x, j, y);
                            auto count = [&](Index b, Index d) {
                                const Index batch = i / w;
                                prefix.emplace(task, batch, -1, -1, -1);
                                prefix.emplace(task, batch, j / 2, -1, -1);
                                prefix.emplace(task, batch, j / 2, b / 2, -1);
                                prefix.emplace(task, batch, j / 2, b / 2, d / 2);
                            };
                            count(x, y);
                            if (task != Task::ab)
                                count(y, x);
                        }
        }
        for (auto [task, i, j, x, y] : prefix) {
            const std::size_t depth = j < 0 ? 1 : x < 0 ? 2 : y < 0 ? 3 : 4;
            ++edges[depth];
            entries[depth] += w * (depth == 1 ? 512 : depth == 2 ? 128 : depth == 3 ? 32 : 8);
        }
        Audit audit{[&](Task t, Index i, Index x, Index j, Index y) {
                        check(actual.emplace(t, i, x, j, y).second, "duplicate sum");
                    },
                    [&](Task, Index depth, Index count) {
                        const auto d = static_cast<std::size_t>(depth);
                        --edges[d];
                        measured[d] += count;
                    }};
        Payload payload{full.plan.peak_payload_bytes / 2 * w};
        const auto r = evaluate(ref, 0, payload, &audit);
        check(actual == expected && std::ssize(actual) < eligible && measured == entries &&
                  edges == std::array<Index, 5>{} && measured[4] < (uhf ? 3 : 2) * 256,
              "sum and prefix work");
        check(r.plan.batch_width == w && same(r.alpha_alpha, full.alpha_alpha) &&
                  same(r.beta_beta, full.beta_beta) && same(r.same_spin, full.same_spin) &&
                  same(r.opposite_spin, full.opposite_spin) &&
                  same(r.correlation, full.correlation) && same(r.total, full.total),
              "batch bits");
        std::cout << "uhf=" << uhf << " width=" << w << " terms=" << actual.size() << '/'
                  << eligible << " final entries=" << measured[4] << '\n';
    }
    if (uhf) {
        auto& u = pair.state.unrestricted.value();
        // Small opposite rotations break both projectors but leave the
        // total diagonal. Keep the canonical defect well below gap/4.
        const R sn = R(1) / R(128), cs = math::sqrt<R>(R(1) - sn * sn);
        auto mix = [&](Matrix<R>& c, Matrix<R>& density, R t) {
            c(1, 1) = c(6, 6) = cs;
            c(6, 1) = t;
            c(1, 6) = -t;
            density(1, 1) = cs * cs;
            density(6, 6) = t * t;
            density(1, 6) = density(6, 1) = cs * t;
        };
        mix(pair.state.coefficients, u.density_alpha, sn);
        mix(u.coefficients_beta, u.density_beta, -sn);
        for (Index i = 0; i < 8; ++i)
            for (Index j = 0; j < 8; ++j)
                pair.state.density(i, j) = u.density_alpha(i, j) + u.density_beta(i, j);
        check(pair.state.density(1, 6) == 0, "hidden spin change");
        reject([&] { mp2(ref); }, "alpha: MP2 occupied projector");
        pair.state.coefficients = eye<R>(8);
        u.density_alpha(1, 1) = 1;
        u.density_alpha(1, 6) = u.density_alpha(6, 1) = u.density_alpha(6, 6) = 0;
        for (Index i = 0; i < 8; ++i)
            for (Index j = 0; j < 8; ++j)
                pair.state.density(i, j) = u.density_alpha(i, j) + u.density_beta(i, j);
        reject([&] { mp2(ref); }, "beta: MP2 occupied projector");
    } else {
        reject([&] { mp2(ref, {1}); }, "frozen boundary", invalid_input);
        pair.level(4, R(-3));
        reject([&] { mp2(ref, {1}); }, "reference gap");
    }
}

// With symmetry each spin has its own core, and that of beta is not the first column: the
// exchange with the open orbital 2 lowers level 0 of alpha below level 1.
template <RealScalar R> void labelled_cores() {
    Model<R> m(6, 3, 2, true);
    m.pair(0, 2, 2, 0, R(2));
    auto& beta = m.state.unrestricted->orbital_energies_beta;
    for (const auto& [p, h, a, b] : {std::array<int, 4>{0, -3, -5, -3},
                                     {1, -4, -4, -4},
                                     {2, 0, -2, -2},
                                     {3, 1, 1, 1},
                                     {4, 2, 2, 2},
                                     {5, 3, 3, 3}}) {
        m.h(p, p) = R(h);
        m.state.orbital_energies(p) = R(a);
        beta(p) = R(b);
    }
    symmetry::Adaptation<R> group;
    symmetry::SpeciesSet<R> catalogue;
    group.frame = eye<R>(6);
    group.retained = Matrix<R>(6, 6);
    group.class_sizes = {1, 1};
    auto sign = eye<R>(6);
    for (int t : {0, 1}) {
        symmetry::Member<R> member;
        member.degree = 1;
        member.characters = {{1}, {R(1 - 2 * t)}};
        group.blocks.push_back(
            {"", 1, 3, 3 * t, false, symmetry::FiniteSpecies{catalogue.species.size()}});
        catalogue.species.push_back({"", 1, {member}});
    }
    for (Index p = 0; p < 6; ++p) {
        group.retained(p, 3 * (p % 2) + p / 2) = 1;
        sign(p, p) = R(p % 2 ? -1 : 1);
        m.state.labels[0].push_back({static_cast<std::size_t>(p % 2), p / 2, 0});
    }
    m.state.labels[1] = m.state.labels[0];
    group.coefficients = group.retained.clone();
    group.checks.emplace_back(std::move(sign), 1);
    scf::Blocking<R> blocking;
    m.options.prepare = [&](auto&) -> const scf::Blocking<R>& { return blocking; };
    auto ref = m.ref();
    ref.adapted = &group;
    ref.catalogue = &catalogue;
    const auto r = test::with_builder<R>(ref, {1});
    check(r.canonical_defect == 0 && r.forbidden > 0 && r.alpha.frozen == std::vector<Index>{0} &&
              r.beta.frozen == std::vector<Index>{1},
          "cores of the spins with symmetry");
}

// Every sufficient limit, byte by byte, gives the same bits although the batches
// differ. The terms are not dyadic, so the order of a sum shows in the last bits.
// K = 7 and one species: a first hole of AA needs 7^3 + 4 (7^2 + 3*7 + 3^2) = 659
// numbers, the most of all tasks.
template <RealScalar R> void limits(bool uhf) {
    constexpr Index k = 7, holes = 4, rate = 659;
    Model<R> m(k, holes, uhf ? 3 : 4, uhf);
    for (Index p = 0; p < k; ++p)
        m.level(p, R(p < 3 ? p - 9 : p == 3 ? (uhf ? 0 : -6) : p + 5) + R(1) / R(p + 3));
    Index seed = 11;
    for (Index i = 0; i < holes; ++i)
        for (Index a = holes; a < k; ++a)
            for (Index j = 0; j <= i; ++j)
                for (Index b = holes; b < k; ++b) {
                    seed = seed * 48271 % 2147483647;
                    m.pair(i, a, j, b, R(seed % 101 - 50) / R(9973));
                }
    // By value; for the binary types as before the correction of 2026-12-24.
    const long bits = scalar_traits<R>::precision();
    const Index number = bits == 24    ? 4
                         : bits == 53  ? 8
                         : bits == 113 ? 16
                         : bits == 256 ? 72
                         : bits == 512 ? 104
                                       : 0;
    check(number > 0, "unknown precision");
    const auto at = [&](Index limit, Index width) {
        Payload payload{limit};
        auto result = evaluate(m.ref(), 0, payload);
        check(result.plan.batch_width == width &&
                  result.plan.peak_payload_bytes == width * rate * number &&
                  payload.peak == width * rate * number && payload.live == 0,
              "plan at a limit");
        return result;
    };
    const auto widest = at(std::numeric_limits<Index>::max(), holes);
    const auto agrees = [&](const Mp2Result<R>& r) {
        check(same(r.alpha_alpha, widest.alpha_alpha) && same(r.beta_beta, widest.beta_beta) &&
                  same(r.opposite_spin, widest.opposite_spin) &&
                  same(r.same_spin, widest.same_spin) && same(r.correlation, widest.correlation) &&
                  same(r.total, widest.total),
              "bits under a limit");
    };
    check(widest.alpha_alpha < 0 && widest.beta_beta < 0 && widest.opposite_spin < 0,
          "nonzero components");
    for (Index width = 1; width <= holes; ++width) {
        agrees(at(width * rate * number, width));
        if (width > 1)
            agrees(at(width * rate * number - 1, width - 1));
    }
    // Four columns of numbers of 64 bytes, the size without the word, hold three.
    if (bits == 256)
        agrees(at(4 * rate * 64, 3));
    Payload small{rate * number - 1};
    try {
        evaluate(m.ref(), 0, small);
    } catch (const Error& e) {
        check(e.kind() == invalid_input && e.location() == "mp2.memory_mib" && !small.peak &&
                  e.what() == "MP2 transformation needs at least " + std::to_string(rate * number) +
                                  " bytes",
              e.what());
        return;
    }
    throw std::runtime_error("missing refusal of the limit");
}

// Rounded sign model. See the exact rational envelope in mp2-test-values.py.
template <RealScalar R> void envelope() {
    Model<R> m(3, 1, 1);
    const R e = scalar_traits<R>::epsilon(), x = R(1) / R(64), y = x / R(2);
    m.pair(0, 1, 0, 1, x);
    m.pair(0, 2, 0, 2, y);
    m.pair(0, 1, 0, 2, e);
    m.h(1, 1) += x;
    m.h(2, 2) += y;
    m.state.coefficients(1, 1) += e;
    m.state.coefficients(2, 1) = e;
    symmetry::Adaptation<R> a;
    a.frame = eye<R>(3);
    a.retained = eye<R>(3);
    a.coefficients = eye<R>(3);
    auto sign = eye<R>(3);
    sign(2, 2) = -1;
    a.checks.emplace_back(std::move(sign), 1);
    a.blocks = {{"", 1, 2, 0, false, symmetry::AxialSpecies{0, {}, 1}},
                {"", 1, 1, 2, false, symmetry::AxialSpecies{0, {}, -1}}};
    symmetry::SpeciesSet<R> catalogue;
    m.state.labels[0] = {{0, 0, 0}, {0, 1, 0}, {1, 0, 0}};
    scf::Blocking<R> blocking;
    m.options.prepare = [&](auto&) -> const scf::Blocking<R>& { return blocking; };
    const auto r = mp2(Mp2Reference<R>{m.problem, m.state, m.options, &a, &catalogue});
    // After masking, the two nonzero dots involving column 1 are
    // x*(1+e), then x*(1+2e) rounded. The square rounds to x^2*(1+4e).
    const R rounded = -(x * x / R(2) + y * y / R(4) + R(2) * e * x * x);
    check(r.forbidden == 2 && r.transformed == 2 && r.opposite_spin == rounded && r.same_spin == 0,
          "fixed-input envelope");
}

// Isolate the three inherited inclusive norm comparisons at the public
// boundary. Each artificial perturbation contributes just one entry.
template <RealScalar R> void frame_gates() {
    Model<R> m(2, 1, 1);
    symmetry::Adaptation<R> a;
    a.frame = eye<R>(2);
    a.retained = eye<R>(2);
    a.coefficients = eye<R>(2);
    auto sign = eye<R>(2);
    sign(1, 1) = -1;
    a.checks.emplace_back(std::move(sign), 1);
    a.blocks = {{"", 1, 1, 0, false, symmetry::AxialSpecies{0, {}, 1}},
                {"", 1, 1, 1, false, symmetry::AxialSpecies{0, {}, -1}}};
    symmetry::SpeciesSet<R> catalogue;
    m.state.labels[0] = {{0, 0, 0}, {1, 0, 0}};
    scf::Blocking<R> blocking;
    m.options.prepare = [&](auto&) -> const scf::Blocking<R>& { return blocking; };
    Mp2Reference<R> ref{m.problem, m.state, m.options, &a, &catalogue};
    const auto clean = mp2(ref);
    auto probe = [&](R& entry, const R& gate, const char* reason) {
        entry = math::adjacent(gate, false);
        mp2(ref);
        entry = gate;
        mp2(ref);
        entry = math::adjacent(gate, true);
        reject([&] { mp2(ref); }, reason);
        entry = 0;
    };
    probe(a.checks.front().first(1, 0), allowance<R>(4), "occupied projector");
    probe(a.retained(0, 1), *clean.frame, "off-species leakage");
    probe(a.coefficients(1, 0), *clean.leakage, "slice reconstruction");
    // An ill-conditioned overlap, condition number 2^16: the SCF and the adaptation have the same
    // spectrum, as the caller must ensure, and both limits are those of this spectrum. The output
    // names the limits in use.
    const R e = scalar_traits<R>::epsilon();
    m.state.overlap_eigenvalues(0) = R(1) / R(65536);
    a.metric = linalg::metric_limit<R>(m.state.overlap_eigenvalues, 2).value();
    a.invariance = linalg::invariance_limit<R>(m.state.overlap_eigenvalues, 2).value();
    check(a.metric == R(2048) * e && a.invariance == R(65536) * e, "limits of the fixture");
    const auto wide = mp2(ref);
    check(wide.metric == a.metric && *wide.leakage == a.metric * math::sqrt(R(2)) &&
              *wide.frame == *clean.frame,
          "limits of an ill-conditioned overlap in the output");
    probe(a.checks.front().first(1, 0), a.invariance, "occupied projector");
    probe(a.retained(0, 1), *clean.frame, "off-species leakage");
    probe(a.coefficients(1, 0), *wide.leakage, "slice reconstruction");
}

template <RealScalar R> void run() {
    confirmation<R>();
    analytic<R>();
    spin_gates<R>();
    compensation<R>();
    frame_gates<R>();
    envelope<R>();
    fragments<R>(false);
    fragments<R>(true);
    labelled_cores<R>();
    limits<R>(false);
    limits<R>(true);
    calibration<R>(false);
    calibration<R>(true);
    determinant<R>();
    gates<R>();
}
} // namespace
int main(int argc, char**) {
    try {
        establish_numerical_context({.mpfr_precision_bits = argc > 1 ? 512 : 256});
        if (argc == 1) {
            range<Binary32>();
            run<Binary32>();
            run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>();
#endif
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

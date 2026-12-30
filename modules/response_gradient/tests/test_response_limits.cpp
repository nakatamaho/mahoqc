// The contract of the orbital response: shapes, forms and their order, gates on both sides, the
// outcomes of the solver with their texts, the two warnings, the resolution, and results that
// leave the range although every number that enters is finite.
// docs/verification/mp2-gradients.md, "Tests of the response"; docs/design/mp2-gradients.md,
// "Outcomes, errors and warnings".
#include "equation.hpp"
#include "handmade.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <limits>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;
using enum ErrorKind;

// The models of both fixtures by name.
struct Files {
    const JsonValue &closed_and_unrestricted, &open;
};
const JsonValue& named(const Files& files, std::string_view name) {
    return test::named(name.find("rohf") == std::string_view::npos ? files.closed_and_unrestricted
                                                                   : files.open,
                       name);
}

// ---- shapes and forms ---------------------------------------------------------------------
template <RealScalar R> void forms(const Files& file) {
    const auto wrong = [&](const char* name, const std::string& what, auto&& change) {
        Model<R> m(named(file, name));
        change(m);
        reject([&] { m.run(); }, "Orbital response: inconsistent " + what, internal_error);
    };
    const char *const closed = "rhf-dropped", *const open = "uhf-residual",
                      *const common = "rohf-dropped";
    for (const char* name : {closed, open, common}) {
        wrong(name, "method", [](auto& m) { m.method = static_cast<scf::Method>(3); });
        wrong(name, "number of orbital sets", [](auto& m) {
            m.method = m.method == scf::Method::rhf ? scf::Method::uhf : scf::Method::rhf;
        });
        wrong(name, "form of the densities", [](auto& m) { m.spin_summed = !m.spin_summed; });
        wrong(name, "integrals", [](auto& m) { m.eri.pop_back(); });
        wrong(name, "integrals", [](auto& m) { m.eri.resize(m.eri.size() + 1); });
        wrong(name, "integrals", [](auto& m) {
            m.eri.resize(m.eri.size() + static_cast<std::size_t>(m.k * m.k * m.k));
        });
        wrong(name, "integrals", [](auto& m) { m.overlap = Matrix<R>(m.k, m.k - 1); });
        wrong(name, "overlap reduction",
              [](auto& m) { m.reduction.spectrum = Vector<R>(m.k - 1); });
        wrong(name, "overlap reduction",
              [](auto& m) { m.reduction.dropped = Matrix<R>(m.k, m.k - m.n + 1); });
        wrong(name, "overlap reduction", [](auto& m) { m.reduction.retained = Matrix<R>(m.k, 1); });
        for (const bool last : {false, true}) {
            const auto set = [last](auto& m) -> SpinData<R>& {
                return last ? m.spins.back() : m.spins.front();
            };
            wrong(name, last && std::string_view(name) != closed ? "orbitals" : "",
                  [&](auto& m) { set(m).c = Matrix<R>(m.k, m.n - 1); });
            wrong(name, "orbitals", [&](auto& m) { set(m).levels = Vector<R>(m.n + 1); });
            wrong(name, "orbitals", [&](auto& m) { set(m).fock = Matrix<R>(m.n, m.n + 1); });
            wrong(name, "orbitals", [&](auto& m) { set(m).density = Matrix<R>(m.k, 1); });
            wrong(name, "orbitals", [&](auto& m) { set(m).fock_ao = Matrix<R>(m.k + 1, m.k); });
            wrong(name, "orbitals", [&](auto& m) { ++set(m).occupied; });
            wrong(name, std::string_view(name) == common ? "common orbitals" : "orbitals",
                  [&](auto& m) { ++(last ? m.n_beta : m.n_alpha); });
            wrong(name, "orbital labels", [&](auto& m) { set(m).labels.resize(at(m.n)); });
            wrong(name, "densities", [&](auto& m) { set(m).correction = Matrix<R>(m.n, m.n + 1); });
            wrong(name, "densities", [&](auto& m) { set(m).theta = Matrix<R>(m.k, m.n + 1); });
            // Columns: too few, twice the same, not ascending, virtual, negative.
            const std::string columns = "frozen and active orbitals";
            wrong(name, columns, [&](auto& m) { set(m).frozen.pop_back(); });
            wrong(name, columns, [&](auto& m) { set(m).frozen = {set(m).active.front()}; });
            wrong(name, columns, [&](auto& m) {
                auto& s = set(m);
                s.active.insert(s.active.begin(), s.frozen.begin(), s.frozen.end());
                s.frozen.clear();
                std::ranges::sort(s.active, std::greater{});
            });
            wrong(name, columns, [&](auto& m) { set(m).frozen = {set(m).occupied}; });
            wrong(name, columns, [&](auto& m) { set(m).frozen = {-1}; });
            const std::string elements = "elements of the density correction";
            wrong(name, elements, [&](auto& m) {
                auto& s = set(m);
                s.correction(m.n - 1, m.n - 2) += R(1);
            });
            wrong(name, elements, [&](auto& m) {
                auto& s = set(m);
                // Between the spaces only an active orbital may have an element.
                const Index i = s.frozen[0];
                s.correction(i, m.n - 1) = s.correction(m.n - 1, i) = R(1);
            });
            wrong(name, elements, [&](auto& m) { // in one triangle alone
                auto& s = set(m);
                s.correction(m.n - 1, s.active[0]) += R(1);
            });
            wrong(name, elements, [&](auto& m) {
                auto& s = set(m);
                s.correction(s.frozen[0], s.frozen[0]) = R(1);
            });
            wrong(name, "columns of Theta of a frozen orbital",
                  [&](auto& m) { set(m).theta(m.k - 1, set(m).frozen[0]) = R(1); });
        }
        const std::string limits = "options or limits";
        wrong(name, limits, [](auto& m) { m.options.threshold = R(0); });
        wrong(name, limits, [](auto& m) { m.options.threshold = -R(1); });
        wrong(name, limits, [](auto& m) { m.options.max_iterations = 0; });
        wrong(name, limits, [](auto& m) { m.gap = -R(1); });
        wrong(name, limits, [](auto& m) { m.orbital_gradient = R(0); });
    }
    // What only ROHF fills, and the symmetry data.
    const Model<R> m(named(file, open));
    const auto refused = [&](const std::string& what, auto&& change,
                             const symmetry::Adaptation<R>* adaptation = nullptr) {
        auto orbitals = m.orbitals();
        change(orbitals);
        reject(
            [&] {
                relaxed_densities<R>(orbitals, m.densities(), m.problem(), m.reduction, adaptation,
                                     m.options);
            },
            "Orbital response: inconsistent " + what, internal_error);
    };
    auto extents = m.problem();
    extents.eri_shape = {m.k, m.k, 1, m.k * m.k};
    reject(
        [&] {
            relaxed_densities<R>(m.orbitals(), m.densities(), extents, m.reduction, nullptr,
                                 m.options);
        },
        "Orbital response: inconsistent integrals", internal_error);
    const std::vector<scf::OrbitalLabel> one{{0, 0, 0}};
    refused("common orbitals", [&](auto& x) { x.common.coefficients = m.spins[0].c; });
    refused("common orbitals", [&](auto& x) { x.common.labels = one; });
    refused("common orbitals", [&](auto& x) { x.common.closed = 1; });
    refused("common orbitals", [&](auto& x) { x.common.open = 1; });
    refused("common orbitals", [&](auto& x) { x.common.virtuals = 1; });
    refused("orbitals", [&](auto& x) { x.spins[0].rotation = m.spins[0].fock; });
    refused("orbitals", [&](auto& x) { x.spins[1].rotation = m.spins[0].fock; });
    symmetry::Adaptation<R> adapted;
    adapted.blocks = {{"a", 1, m.n - 1, 0, false}, {"b", 1, 1, m.n - 1, false}};
    refused("orbital labels", [](auto&) {}, &adapted);
    std::vector<scf::OrbitalLabel> labels;
    for (Index p = 0; p + 1 < m.n; ++p)
        labels.push_back({0, p, 0});
    labels.push_back({1, 0, 0});
    symmetry::Adaptation<R> fewer; // whole copies of fewer orbitals
    fewer.blocks = {{"a", 1, m.n - 1, 0, false}};
    const std::vector<scf::OrbitalLabel> some(labels.begin(), labels.end() - 1);
    refused(
        "orbital labels", [&](auto& x) { x.spins[0].labels = x.spins[1].labels = some; }, &fewer);
    std::vector<scf::OrbitalLabel> other = labels;
    other.back() = {0, 0, 0}; // a copy that occurs twice
    refused("orbital labels", [&](auto& x) { x.spins[0].labels = labels; }, &adapted);
    refused(
        "orbital labels",
        [&](auto& x) {
            x.spins[0].labels = labels;
            x.spins[1].labels = other;
        },
        &adapted);
}

// Counts and indices at both ends of their type, the counts in every combination with the right
// ones. All are refused as a form, before anything is calculated with them: a build with sanitizers
// ends at a sum or a difference that leaves the type.
template <RealScalar R> void extreme_counts(const Files& file) {
    constexpr Index low = std::numeric_limits<Index>::min(),
                    high = std::numeric_limits<Index>::max();
    for (const char* name : {"rhf-dropped", "uhf-residual", "rohf-dropped"}) {
        const Model<R> m(named(file, name));
        const CorrelationDensities<R> densities = m.densities();
        ResponseOrbitals<R> x = m.orbitals();
        scf::ScfProblem<R> p = m.problem();
        ResponseOptions<R> options = m.options;
        symmetry::Adaptation<R> adapted;
        const symmetry::Adaptation<R>* adaptation = nullptr;
        const auto run = [&] {
            relaxed_densities<R>(x, densities, p, m.reduction, adaptation, options);
        };
        const auto refused = [&] {
            reject(run, "Orbital response: inconsistent ", internal_error);
        };
        // Every combination of the places but the right one.
        const auto counts = [&](const std::vector<Index*>& places) {
            std::vector<std::array<Index, 4>> values;
            int combinations = 1;
            for (const Index* place : places) {
                values.push_back({*place, low, -1, high});
                combinations *= 4;
            }
            for (int c = combinations - 1; c >= 0; --c) {
                for (std::size_t i = 0, rest = static_cast<std::size_t>(c); i < places.size();
                     ++i, rest /= 4)
                    *places[i] = values[i][rest % 4];
                if (c > 0)
                    refused();
            }
        };
        counts({&p.n_alpha, &p.n_beta, &x.common.closed, &x.common.open, &x.common.virtuals});
        if (x.spins.size() == 1)
            counts({&p.n_alpha, &p.n_beta, &x.spins[0].occupied});
        else
            counts({&p.n_alpha, &p.n_beta, &x.spins[0].occupied, &x.spins[1].occupied});
        for (Index& extent : p.eri_shape)
            counts({&extent});
        for (auto& s : x.spins)
            for (std::span<const Index>* list : {&s.frozen, &s.active}) {
                const std::span<const Index> right = *list;
                std::vector<Index> columns(right.begin(), right.end());
                *list = columns;
                counts({&columns.front()});
                counts({&columns.back()});
                *list = right;
            }
        run();
        // The symmetry data: one species, one copy for each orbital.
        adapted.blocks = {{"a", 1, m.n, 0, false}};
        adaptation = &adapted;
        std::vector<scf::OrbitalLabel> labels;
        for (Index q = 0; q < m.n; ++q)
            labels.push_back({0, q, 0});
        std::vector<std::span<const scf::OrbitalLabel>*> lists;
        for (auto& s : x.spins)
            lists.push_back(&s.labels);
        if (m.method == scf::Method::rohf)
            lists.push_back(&x.common.labels);
        for (auto* list : lists)
            *list = labels;
        run();
        counts({&adapted.blocks[0].dimension, &adapted.blocks[0].copies});
        for (auto* list : lists)
            for (const std::size_t place : {std::size_t{0}, labels.size() - 1}) {
                std::vector<scf::OrbitalLabel> other = labels;
                *list = other;
                counts({&other[place].copy, &other[place].row});
                other[place].species = std::numeric_limits<std::size_t>::max();
                refused();
                *list = labels;
            }
        // More steps than can be counted are a limit like any other.
        options.max_iterations = high;
        run();
        options.max_iterations = low;
        refused();
    }
}

// Two partners of a copy are frozen together or not at all, whatever their place. The occupied
// levels are 3, 0, 0, 3 with the core in the middle; the other spin is in order.
template <RealScalar R> void split_copies() {
    symmetry::Adaptation<R> adapted;
    adapted.blocks = {{"a", 1, 3, 0, false}, {"e", 2, 1, 3, false}};
    // The copy of e begins at column `first`.
    const auto labels = [](Index first) {
        std::vector<scf::OrbitalLabel> out;
        for (Index p = 0, copy = 0; p < 5; ++p) {
            if (p == first || p == first + 1)
                out.push_back({1, 0, p - first});
            else
                out.push_back({0, copy++, 0});
        }
        return out;
    };
    for (const std::size_t set : {0U, 1U})
        for (const Index first : {0, 1, 2}) {
            Input<R> x = hand<R>(5, 5, 4, 2, R(1));
            x.method = scf::Method::uhf;
            x.spin_summed = false;
            x.spins.push_back(std::move(hand<R>(5, 5, 4, 2, R(1)).spins[0]));
            for (auto& s : x.spins)
                s.labels = labels(0);
            auto& s = x.spins[set];
            s.frozen = {1, 2};
            s.active = {0, 3};
            s.labels = labels(first);
            for (const Index p : {0, 1, 2, 3})
                s.levels(p) = s.fock(p, p) = R(p == 0 || p == 3 ? 3 : 0);
            const auto run = [&] {
                relaxed_densities<R>(x.orbitals(), x.densities(), x.problem(), x.reduction,
                                     &adapted, x.options);
            };
            if (first == 1) {
                run();
                continue;
            }
            const std::string text = "Orbital response: inconsistent orbital labels";
            reject(run, text, internal_error);
            // Equal levels of the partners would be refused by the gap, which comes later.
            s.levels(first) = s.levels(first + 1);
            reject(run, text, internal_error);
        }
}

// ---- numbers that are not finite, and the order of two faults -------------------------------
template <RealScalar R> void finite_input(const Files& file) {
    const R infinity = scalar_traits<R>::largest() * R(2), nan = infinity - infinity;
    for (const char* name : {"rhf-dropped", "uhf-residual", "rohf-dropped"})
        for (const R& bad : {infinity, R(-infinity), nan}) {
            const auto wrong = [&](const std::string& what, auto&& change) {
                Model<R> m(named(file, name));
                change(m);
                reject([&] { m.run(); }, "Orbital response: nonfinite " + what, numerical_failure);
                // A form that is wrong too comes first; the gate of the modes comes later.
                m.options.max_iterations = 0;
                reject([&] { m.run(); }, "options or limits", internal_error);
                m.options.max_iterations = default_response_options<R>().max_iterations;
                m.reduction.spectrum(0) = m.reduction.spectrum(1);
                if (what != "overlap eigenvalue")
                    reject([&] { m.run(); }, "Orbital response: nonfinite " + what,
                           numerical_failure);
            };
            wrong("overlap", [&](auto& m) { m.overlap(m.k - 1, 0) = bad; });
            wrong("AO repulsion", [&](auto& m) { m.eri.back() = bad; });
            wrong("overlap eigenvalue", [&](auto& m) { m.reduction.spectrum(m.k - 1) = bad; });
            for (const bool last : {false, true}) {
                const auto set = [last](auto& m) -> SpinData<R>& {
                    return last ? m.spins.back() : m.spins.front();
                };
                wrong("coefficients", [&](auto& m) { set(m).c(0, m.n - 1) = bad; });
                if (std::string_view(name) == "rohf-dropped") {
                    // Also where U must be zero.
                    for (const Index p : {Index{0}, Index{3}})
                        wrong("rotation of a spin", [&](auto& m) { set(m).rotation(0, p) = bad; });
                    wrong("common coefficients",
                          [&](auto& m) { m.common.c(m.k - 1, m.n - 1) = bad; });
                }
                wrong("orbital energy", [&](auto& m) { set(m).levels(m.n - 1) = bad; });
                wrong("Fock matrix over the orbitals",
                      [&](auto& m) { set(m).fock(0, m.n - 1) = bad; });
                wrong("density", [&](auto& m) { set(m).density(m.k - 1, 0) = bad; });
                wrong("Fock matrix over the basis functions",
                      [&](auto& m) { set(m).fock_ao(m.k - 1, 0) = bad; });
                wrong("density correction", [&](auto& m) { set(m).correction(m.n - 1, 0) = bad; });
                wrong("density correction", [&](auto& m) {
                    set(m).correction(set(m).frozen[0], set(m).frozen[0]) = bad;
                });
                wrong("Theta", [&](auto& m) { set(m).theta(0, set(m).frozen[0]) = bad; });
            }
            wrong("gap gate", [&](auto& m) { m.gap = bad; });
            wrong("limit of the orbital gradient", [&](auto& m) { m.orbital_gradient = bad; });
            wrong("response threshold", [&](auto& m) { m.options.threshold = bad; });
        }
}

// Both gates, on both sides, and their order.
template <RealScalar R> void gates(const Files& file) {
    const std::string modes = "Orbital response: the gap between the retained and the dropped",
                      core = "Orbital response: inconsistent gap between frozen and active levels";
    for (const char* name : {"rhf-dropped", "uhf-dropped", "rohf-dropped"}) {
        Model<R> m(named(file, name));
        auto& s = m.reduction.spectrum;
        // One and a power of two, so that the differences are exact.
        for (Index p = 1; p < m.k; ++p)
            s(p) = R(1);
        const R exact = R(64) * scalar_traits<R>::epsilon();
        s(0) = R(1) - exact;
        m.run();
        s(0) = R(1) - exact / R(2);
        reject([&] { m.run(); }, modes, numerical_failure);
        s(m.k - 1) = R(4); // the gate grows with the largest eigenvalue
        s(0) = R(1) - exact * R(2);
        reject([&] { m.run(); }, modes, numerical_failure);
        s(0) = R(1) - exact * R(4);
        m.run();
        // The modes come before the core.
        m.gap = scalar_traits<R>::largest();
        reject([&] { m.run(); }, core, internal_error);
        s(0) = s(1);
        reject([&] { m.run(); }, modes, numerical_failure);
    }
    // Gap of one, gate 1 and just below; gates between the gap and its double, the divisor.
    for (const std::size_t set : {0U, 1U}) {
        Input<R> x = hand<R>(4, 4, 3, 1, R(1));
        x.method = scf::Method::uhf;
        x.spin_summed = false;
        Input<R> other = hand<R>(4, 4, 3, 1, R(1));
        other.spins[0].levels(0) = -R(8);
        x.spins.push_back(std::move(other.spins[0]));
        if (set == 1)
            std::swap(x.spins[0], x.spins[1]);
        for (const R& gate : {R(1), R(R(3) / R(2))}) {
            x.gap = gate;
            reject([&] { x.run(); }, core, internal_error);
        }
        x.gap = math::adjacent(R(1), false);
        x.run();
        // Before the solver, whose right-hand side is not finite.
        for (auto& s : x.spins)
            for (Index a = 0; a < 4; ++a)
                s.theta(1, 3) = -(s.theta(3, 1) = scalar_traits<R>::largest());
        reject([&] { x.run(); }, "invalid arithmetic in the response solver", numerical_failure);
        x.gap = R(1);
        reject([&] { x.run(); }, core, internal_error);
    }
    // A gate of zero is allowed, equal levels are not.
    {
        Input<R> x = hand<R>(4, 4, 3, 1, R(1));
        x.gap = R(0);
        x.run();
        x.spins[0].levels(1) = x.spins[0].levels(0);
        reject([&] { x.run(); }, core, internal_error);
    }
    // Three frozen and three active columns: one pair without a gap, at every place.
    for (const Index frozen : {0, 1, 2})
        for (const Index active : {3, 4, 5}) {
            Input<R> x = hand<R>(7, 7, 6, 3, R(1));
            for (Index p = 0; p < 6; ++p)
                x.spins[0].levels(p) = R(p < 3 ? 0 : 4);
            x.gap = R(2);
            x.run();
            x.spins[0].levels(frozen) = R(1);
            x.spins[0].levels(active) = R(3);
            reject([&] { x.run(); }, core, internal_error);
        }
    // A core that is not the lowest one.
    for (const char* name : {"rhf-core", "uhf-3-2-core", "rohf-4-2-core"}) {
        Model<R> m(named(file, name));
        auto& s = m.spins.back();
        s.correction = Matrix<R>(m.n, m.n);
        s.theta = Matrix<R>(m.k, m.n);
        std::vector<Index> all = s.active;
        all.insert(all.end(), s.frozen.begin(), s.frozen.end());
        s.active.assign(s.frozen.begin(), s.frozen.end());
        s.frozen.clear();
        std::ranges::sort(all);
        for (const Index i : all)
            if (i != s.active.front())
                s.frozen.push_back(i);
        reject([&] { m.run(); }, core, internal_error);
    }
}

// ---- solver, thresholds, warnings -----------------------------------------------------------
template <RealScalar R> void outcomes(const Files& file) {
    const ResponseOptions<R> defaults = default_response_options<R>();
    check(defaults.threshold == scf::default_options<R>().orbital_gradient &&
              defaults.max_iterations == 200 && !defaults.compensated,
          "default options");
    Model<R> m(named(file, "uhf-residual"));
    m.options.threshold = R(1000);
    check(m.run().response.threshold == defaults.threshold, "a looser threshold loosens the test");
    m.options.as_given = true;
    check(m.run().response.threshold == R(1000), "a threshold that is used as it is given");
    m.options.as_given = false;
    m.options.threshold = defaults.threshold / R(2);
    const RelaxedDensities<R> tight = m.run();
    check(tight.response.threshold == m.options.threshold &&
              tight.response.residual <= m.options.threshold && tight.response.iterations > 2 &&
              tight.response.residual_checks >= 1,
          "a tighter threshold");
    // The solver gets the threshold that is reported: A is one, and y alone decides whether a
    // step is made.
    const R tau = defaults.threshold;
    const auto single = [&](const R& y, const R& asked, bool step, const std::string& what) {
        Input<R> x = diagonal<R>({R(1)});
        x.spins[0].theta(0, 1) = R(2) * y;
        x.spins[0].fock_ao(1, 1) = R(1);
        x.options.threshold = asked;
        const RelaxedDensities<R> found = x.run();
        check(found.response.iterations == (step ? 1 : 0) &&
                  found.response.residual_checks == (step ? 1 : 0) &&
                  found.relaxed[0](1, 0) == (step ? y : R(0)) &&
                  found.response.residual == (step ? R(0) : y) &&
                  found.response.threshold == math::min(asked, tau) &&
                  found.measured.asymmetry_defect == R(0),
              "threshold of the solver: " + what);
    };
    single(R(2) * tau, R(4) * tau, true, "a looser one is not used");
    single(R(3) * tau / R(4), tau / R(2), true, "a tighter one is used");
    single(R(3) * tau / R(4), tau, false, "below the default");
    single(tau, R(4) * tau, false, "equal to the default");
    single(tau / R(2), tau / R(2), false, "equal to a tighter one");
    m.options.max_iterations = 2;
    try {
        m.run();
        check(false, "two steps are enough");
    } catch (const Error& e) {
        const std::string text = e.what(), limit = format_decimal(m.options.threshold);
        check(e.kind() == not_converged && e.location().empty() &&
                  text.starts_with("Orbital response: the response equation did not converge after "
                                   "2 steps: residual=") &&
                  text.ends_with(" must be at most " + limit),
              text);
    }
    // Without integrals A is the matrix of the gaps 1, 2, 3 and the preconditioner its inverse:
    // one step, where three would be needed otherwise.
    Input<R> gaps = hand<R>(4, 4, 1, 0, R(1));
    for (Index a = 1; a < 4; ++a)
        gaps.spins[0].theta(0, a) = R(2);
    check(gaps.run().response.iterations == 1, "preconditioner of the run");
    // A = 0 and y = 1: no step helps.
    Input<R> none = diagonal<R>({R(0)});
    try {
        none.run();
        check(false, "an equation without a solution is solved");
    } catch (const Error& e) {
        check(
            e.kind() == numerical_failure && e.location().empty() &&
                std::string(e.what()) ==
                    "Orbital response: the response solver did not reach the threshold: residual=" +
                        format_decimal(R(1)) + " must be at most " +
                        format_decimal(defaults.threshold) +
                        "; largest multiplier=" + format_decimal(R(0)),
            e.what());
    }
    // The solver comes before a result that is not finite.
    none.spins[0].fock(0, 1) = none.spins[0].fock(1, 0) = scalar_traits<R>::largest();
    reject([&] { none.run(); }, "did not reach the threshold", numerical_failure);
}

// The public call against a solution made here with the same equation and products that are
// counted: steps, checks, residual, largest multiplier, and the vector y - A z as it is seen in
// the defect of RSP-EQ-111, in all bits.
template <RealScalar R> Index counted(const Input<R>& x, const std::string& what) {
    const auto orbitals = x.orbitals();
    const auto densities = x.densities();
    const auto problem = x.problem();
    const response_gradient::detail::Equation<R> equation(orbitals, densities, problem,
                                                          x.options.compensated);
    const Vector<R>& y = equation.right_hand_side();
    Index products = 0;
    const linalg::SymmetricSolution<R> found = linalg::solve_symmetric<R>(
        {[&](auto v, auto image) {
             ++products;
             equation.apply(v, image);
         },
         [&](auto v, auto image) { equation.precondition(v, image); }},
        y,
        {math::min(x.options.threshold, default_response_options<R>().threshold),
         x.options.max_iterations, R(x.orbital_gradient / (R(1) / R(10)))});
    check(found.outcome == linalg::SolverOutcome::solved, what + ": not solved");
    Vector<R> rest(y.size());
    equation.apply(found.solution, rest);
    for (Index i = 0; i < y.size(); ++i)
        rest(i) = y(i) - rest(i);
    const RelaxedDensities<R> a = x.run(), b = equation.relax(found.solution, rest, x.n < x.k);
    check(a.response.iterations + a.response.residual_checks == products &&
              a.response.iterations == found.iterations &&
              a.response.residual_checks == found.residual_checks &&
              a.response.residual == found.residual &&
              a.response.largest_multiplier == found.largest_element,
          what + ": counts of the run");
    check(a.measured.asymmetry_defect == b.measured.asymmetry_defect &&
              a.energy_correction == b.energy_correction,
          what + ": residual vector of the run");
    return a.response.residual_checks;
}
template <RealScalar R> void restarts(const Files& file) {
    for (const char* name : {"rhf-residual", "uhf-residual", "uhf-dropped", "rohf-residual"})
        counted(Model<R>(named(file, name)), name);
    // Two eigenvalues of M^-1 A that differ by 64 e are one for the solver: its cut after the first
    // step is 64 e. The recomputed residual is then about four times the threshold, whatever the
    // kernel rounds, and a second cycle removes it. The rounding of y - A z is about tau / 8.
    const R e = scalar_traits<R>::epsilon(), size = default_response_options<R>().threshold / e;
    Input<R> x = diagonal<R>({R(1), R(R(2) + R(128) * e)});
    x.spins[0].theta(0, 1) = size / R(4);
    x.spins[0].theta(0, 2) = size / R(2);
    check(counted(x, "two cycles") >= 2, "no second cycle");
}

// f is symmetric up to rounding only. The elements with the virtual row give the coupling and the
// correction, and one that differs from its partner is seen in the defect of RSP-EQ-111.
template <RealScalar R> void unsymmetric_fock() {
    Input<R> x = diagonal<R>({R(1)}); // z = 1
    x.spins[0].fock_ao(1, 1) = R(1);
    x.spins[0].fock(1, 0) = R(1) / R(4);
    x.spins[0].fock(0, 1) = R(1) / R(2);
    const RelaxedDensities<R> y = x.run();
    check(y.relaxed[0](1, 0) == R(1) && y.energy_correction == R(1) / R(2) &&
              y.measured.coupling == R(1) / R(4) && y.measured.asymmetry_defect >= R(1) / R(4),
          "an unsymmetric Fock matrix");
}

template <RealScalar R> void warnings() {
    const std::string negative = "Negative curvature was observed in the response equation: the "
                                 "Hartree-Fock solution appears not to be a minimum.",
                      singular =
                          "The response appears nearly singular. Relaxed density matrices and "
                          "natural occupations may be nonunique or inaccurate. A small residual "
                          "does not establish the accuracy of the forces.";
    const auto run = [](const std::vector<R>& matrix, std::vector<std::string> wanted,
                        const std::string& what) {
        RelaxedDensities<R> x = diagonal<R>(matrix).run();
        check(x.warnings == wanted, what);
        // z = y / A for each virtual orbital, one step for each different eigenvalue of M^-1 A.
        // An element of A is the difference of two numbers near its gap.
        for (std::size_t a = 0; a < matrix.size(); ++a) {
            const R z = x.relaxed[0](static_cast<Index>(a) + 1, 0);
            check(math::abs(R(z * matrix[a] - R(1))) <=
                      x.response.threshold +
                          R(8) * scalar_traits<R>::epsilon() * (R(1) + math::abs(z)),
                  what + ": solution");
        }
        // The rounding of the small element can ask for a further cycle.
        const Index n = std::ssize(matrix), steps = x.response.iterations;
        check(n == 1 ? steps == 1 && x.response.residual_checks == 1 : steps >= n,
              what + ": steps");
        return x;
    };
    const R tau = scf::default_options<R>().orbital_gradient, small = R(2) * tau;
    run({R(1)}, {}, "no warning");
    const RelaxedDensities<R> x = run({-R(1)}, {negative}, "negative curvature");
    check(x.response.negative_curvature && !x.response.near_singular, "flags");
    // The preconditioner is one here, so that A is the Ritz value: 2 tau_S is below tau_S / m_0.
    for (const R& value : {small, R(-small)}) {
        const RelaxedDensities<R> y = run({value}, {singular}, "nearly singular");
        check(!y.response.negative_curvature && y.response.near_singular, "flags");
        check(y.response.resolution == tau / (R(1) / R(10)), "resolution");
    }
    run({small, -R(1)}, {negative, singular}, "both warnings");
    // The limit of the SCF that the reference applied, not the default, gives the resolution.
    Input<R> tight = diagonal<R>({small});
    tight.orbital_gradient = tau / R(16);
    const auto y = tight.run();
    check(y.warnings.empty() && !y.response.near_singular &&
              y.response.resolution == tight.orbital_gradient / (R(1) / R(10)),
          "a tighter limit of the SCF does not reach the resolution");
}

// y of one unknown pair by hand: D(0) has 1, 1, 1, -1 at (00), (12), (21), (22), and
// (10|00) = (10|22) = 1, (10|12) = e/4. The Coulomb sum is 2 + e/2 + e/2 - 2, which a plain sum
// loses, half of the exchange 1; the choice of the sums is that of the caller.
template <RealScalar R> void sums_of_the_run() {
    Input<R> x = hand<R>(3, 3, 1, 0, R(1));
    auto& d = x.spins[0].correction;
    d(0, 0) = d(1, 2) = d(2, 1) = R(1);
    d(2, 2) = -R(1);
    const R e = scalar_traits<R>::epsilon();
    repulsion<R>(x, {1, 0, 0, 0}, R(1));
    repulsion<R>(x, {1, 0, 2, 2}, R(1));
    repulsion<R>(x, {1, 0, 1, 2}, R(e / R(4)));
    const auto orbitals = x.orbitals();
    const auto densities = x.densities();
    const auto problem = x.problem();
    for (const bool compensated : {false, true}) {
        const response_gradient::detail::Equation<R> equation(orbitals, densities, problem,
                                                              compensated);
        check(equation.right_hand_side()(0) == (compensated ? R(R(1) - e) : R(1)),
              "sums of the Fock build");
    }
}

// M^-1 v = v / max(|gap|, 1/10), and the unknowns: alpha before beta, i outer, a fastest. The
// levels of beta are in a wrong order.
template <RealScalar R> void preconditioner() {
    Input<R> x = hand<R>(4, 4, 2, 0, R(1));
    x.method = scf::Method::uhf;
    x.spin_summed = false;
    x.spins.push_back(std::move(hand<R>(4, 4, 1, 0, R(1)).spins[0]));
    x.n_beta = 1;
    const std::array<std::array<R, 4>, 2> levels{
        {{R(0), R(1), R(R(65) / R(64)), R(3)}, {R(0), R(5), R(6), -R(7)}}};
    for (std::size_t s = 0; s < 2; ++s)
        for (Index p = 0; p < 4; ++p)
            x.spins[s].levels(p) = levels[s][at(p)];
    const auto orbitals = x.orbitals();
    const auto densities = x.densities();
    const auto problem = x.problem();
    const response_gradient::detail::Equation<R> equation(orbitals, densities, problem, false);
    const R floor = R(1) / R(10);
    const std::array<R, 7> gaps{R(R(65) / R(64)), R(3), floor, R(2), R(5), R(6), R(7)};
    check(equation.size() == 7, "seven unknowns");
    Vector<R> v(7), image(7);
    for (Index i = 0; i < 7; ++i)
        v(i) = R(static_cast<int>(i) - 3);
    equation.precondition(v, image);
    for (Index i = 0; i < 7; ++i)
        check(image(i) == v(i) / gaps[at(i)], "preconditioner, unknown " + std::to_string(i));
}

// ---- results that leave the range -------------------------------------------------------------
template <RealScalar R> void range() {
    const R top = scalar_traits<R>::largest();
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
    const auto core = [&](const R& c) { return hand<R>(2, 2, 2, 1, c); }; // no virtual orbital
    {
        Input<R> x = core(R(1));
        x.spins[0].levels(1) = R(1) / R(4);
        x.spins[0].theta(0, 1) = top / R(4) * R(3);
        refused(x, "closed-shell relaxed density over the orbitals");
    }
    {
        Input<R> x = core(R(4)); // D_mi = 2 Theta, 16 times that over the functions
        x.spins[0].theta(0, 1) = top / R(16);
        refused(x, "closed-shell relaxed density over the basis functions");
        x.spins[0].theta(0, 1) = top / R(128);
        x.run();
    }
    // One orbital, occupied, over two functions; the second is a dropped mode.
    const auto mode = [&](auto&& change) {
        Input<R> x = hand<R>(2, 1, 1, 0, R(4));
        change(x.spins[0]);
        return x;
    };
    refused(mode([&](auto& s) { s.fock_ao(1, 0) = s.fock_ao(0, 1) = top / R(8); }),
            "closed-shell generalized matrix");
    refused(mode([&](auto& s) { s.theta(0, 0) = top / R(2); }),
            "closed-shell generalized matrix over the orbitals");
    refused(mode([&](auto& s) { s.theta(0, 0) = top / R(16); }),
            "correlation part of the energy-weighted density");
    refused(mode([&](auto& s) { s.fock_ao(0, 0) = top / R(128); }), "energy-weighted density");
    refused(mode([&](auto& s) { s.theta(1, 0) = top / R(2); }),
            "correlation part of the matrix of the dropped modes");
    refused(mode([&](auto& s) { s.fock_ao(1, 0) = s.fock_ao(0, 1) = top / R(32); }),
            "matrix of the dropped modes");
    {
        Input<R> x = diagonal<R>({R(R(1) / R(4))}); // z = 4
        x.spins[0].fock(0, 1) = x.spins[0].fock(1, 0) = top / R(4);
        refused(x, "energy correction");
    }
    // Differences of levels that are divided by. Twice the gap may reach the largest number; the
    // multiplier, X and Omega are then exact: F = diag(-top/4, top/4), Theta_01 = top/8.
    const auto levels = [&](Index occupied, Index frozen, const R& low, const R& high) {
        Input<R> x = hand<R>(2, 2, occupied, frozen, R(1));
        x.method = scf::Method::uhf;
        x.spin_summed = false;
        x.n_beta = 0;
        x.spins.push_back(std::move(hand<R>(2, 2, 0, 0, R(1)).spins[0]));
        for (auto& s : x.spins)
            for (const Index p : {0, 1})
                s.levels(p) = s.fock(p, p) = s.fock_ao(p, p) = p == 0 ? low : high;
        return x;
    };
    {
        Input<R> x = levels(2, 1, R(-(top / R(4))), R(top / R(4)));
        x.spins[0].theta(0, 1) = top / R(8);
        const RelaxedDensities<R> y = x.run();
        check(y.relaxed[0](0, 1) == R(1) / R(8) && y.relaxed[0](1, 0) == R(1) / R(8) &&
                  y.energy_weighted(0, 1) == top / R(32) &&
                  y.energy_weighted(0, 0) == -(top / R(4)) && y.measured.asymmetry == R(0) &&
                  y.measured.asymmetry_defect == R(0),
              "the largest divisor");
        const std::string twice = "double gap between frozen and active levels",
                          pair = "gap between occupied and virtual levels";
        // The quotient 1/12 is in the range, its divisor is not; then the gap itself is not.
        const R part = R(3) * (top / R(8));
        x = levels(2, 1, R(-part), part);
        x.spins[0].theta(0, 1) = top / R(8);
        refused(x, twice);
        x = levels(2, 1, R(-(R(2) * part)), R(R(2) * part));
        refused(x, twice);
        std::swap(x.spins[0], x.spins[1]);
        std::swap(x.n_alpha, x.n_beta);
        refused(x, twice);
        // Without a right-hand side too, and with levels in the wrong order.
        x = levels(1, 0, R(-(R(2) * part)), R(R(2) * part));
        refused(x, pair);
        std::swap(x.spins[0], x.spins[1]);
        std::swap(x.n_alpha, x.n_beta);
        refused(x, pair);
        refused(levels(1, 0, R(R(2) * part), R(-(R(2) * part))), pair);
        // The gate of the core comes first, the solver later.
        x = levels(2, 1, R(R(2) * part), R(-(R(2) * part)));
        reject([&] { x.run(); }, "inconsistent gap between frozen and active levels",
               internal_error);
        x = levels(1, 0, R(-(R(2) * part)), R(R(2) * part));
        x.spins[0].theta(0, 1) = top;
        x.spins[0].theta(1, 0) = -top;
        refused(x, pair);
        // Below the limit a pair is solved: z = y / gap.
        x = levels(1, 0, R(-(top / R(4))), R(top / R(4)));
        x.spins[0].theta(0, 1) = top / R(4);
        check(x.run().relaxed[0](1, 0) == R(1) / R(4), "a large gap");
    }
    // Quotients at the lower end. F = diag(0, top/4): D = 2 Theta / top is multiplied by top / 2 in
    // X, so that Omega_c is Theta / 2. The smallest number times top is about 1/2 without subnormal
    // numbers and about 4 e, in units of the smallest subnormal number, with them.
    {
        const R smallest = scalar_traits<R>::smallest_normal(), e = scalar_traits<R>::epsilon(),
                edge = smallest * (top / R(2));
        const bool subnormal = scalar_traits<R>::name != "mpfr";
        check((smallest / R(2) != R(0)) == subnormal, "subnormal numbers");
        const std::string lost = "Orbital response: a multiplier between frozen and active "
                                 "orbitals is below the range of the scalar type";
        for (const std::size_t set : {0U, 1U})
            for (const R& sign : {R(1), R(-1)}) {
                const auto at_end = [&](const R& high, const R& theta) {
                    Input<R> x = levels(2, 1, R(0), high);
                    x.spins[0].theta(0, 1) = sign * theta;
                    if (set == 1) {
                        std::swap(x.spins[0], x.spins[1]);
                        std::swap(x.n_alpha, x.n_beta);
                    }
                    return x;
                };
                const auto kept = [&](const R& high, const R& theta, const R& wanted) {
                    const RelaxedDensities<R> y = at_end(high, theta).run();
                    const R d = sign * y.relaxed[set](0, 1),
                            w = sign * y.energy_weighted_correlation(0, 1);
                    check(d == wanted && math::abs(R(w - theta / R(2))) <= e &&
                              y.measured.asymmetry_defect <= R(4) * e,
                          "a multiplier at the lower end: " + format_decimal(theta));
                };
                const auto below = [&](const R& high, const R& theta) {
                    if (subnormal)
                        kept(high, theta, R(theta / (R(2) * high)));
                    else
                        reject([&] { at_end(high, theta).run(); }, lost, numerical_failure);
                };
                const R high = top / R(4);
                below(high, R(1) / R(16)); // would be zero
                below(high, R(3) / R(16)); // would be rounded up
                below(high, math::adjacent(edge, false));
                kept(high, edge, smallest);
                kept(high, R(1) / R(4), R((R(1) / R(4)) / (top / R(2))));
                kept(high, R(0), R(0));
                // The same limit for divisors of one, of one half and of two.
                kept(R(1) / R(2), smallest, smallest);
                kept(R(1) / R(4), smallest, R(R(2) * smallest));
                below(R(1), smallest);
                if (subnormal)
                    kept(high, R(e / R(2)), R(0)); // lost, and the error is e / 8
            }
        // A gap that leaves the range comes first, also that of the other spin.
        Input<R> x = levels(2, 1, R(0), R(top / R(4)));
        x.spins[0].theta(0, 1) = R(1) / R(16);
        const R part = R(3) * (top / R(8));
        x.spins[1] = std::move(levels(2, 1, R(-part), part).spins[0]);
        x.n_beta = 2;
        refused(x, "double gap between frozen and active levels");
        // A pair whose multiplier is lost is seen by the residual, which is that of the result.
        x = levels(1, 0, R(0), R(top / R(4)));
        x.spins[0].theta(0, 1) = R(1) / R(16);
        if (subnormal)
            check(math::abs(R(x.run().energy_weighted_correlation(0, 1) - R(1) / R(32))) <= e,
                  "a small multiplier of a pair");
        else
            reject([&] { x.run(); }, "did not reach the threshold", numerical_failure);
    }
    {
        Input<R> x = hand<R>(2, 2, 1, 0, R(1));
        x.orbital_gradient = top / R(4);
        refused(x, "resolution");
    }
    // The measured values, each alone.
    {
        Input<R> x = hand<R>(2, 2, 2, 0, R(1));
        x.spins[0].fock(0, 0) = top;
        x.spins[0].levels(0) = -top;
        refused(x, "difference of Fock matrix and levels");
        x = hand<R>(2, 2, 2, 0, R(1));
        x.spins[0].theta(0, 1) = top / R(4) * R(3);
        x.spins[0].theta(1, 0) = -(top / R(4) * R(3));
        refused(x, "asymmetry of the generalized matrix");
        x = hand<R>(2, 2, 2, 0, R(1));
        x.spins[0].fock(0, 1) = x.spins[0].fock(1, 0) = top / R(2);
        x.spins[0].correction(0, 0) = R(4);
        refused(x, "defect of RSP-EQ-111");
    }
    // Elements between species: an overlap that does not belong to the orbitals multiplies
    // large elements of the matrix.
    symmetry::Adaptation<R> adapted;
    adapted.blocks = {{"a", 1, 1, 0, false}, {"b", 1, 1, 1, false}};
    const auto species = [&](auto&& change, const std::string& what) {
        Input<R> x = hand<R>(2, 2, 2, 0, R(1));
        x.overlap(0, 1) = x.overlap(1, 0) = R(16);
        x.spins[0].labels = {{0, 0, 0}, {1, 0, 0}};
        change(x.spins[0]);
        reject(
            [&] {
                relaxed_densities<R>(x.orbitals(), x.densities(), x.problem(), x.reduction,
                                     &adapted, x.options);
            },
            "Orbital response: nonfinite " + what, numerical_failure);
    };
    species([&](auto& s) { s.correction(0, 0) = s.correction(1, 1) = top / R(8) * R(3); },
            "relaxed density between species");
    species([&](auto& s) { s.theta(0, 0) = s.theta(1, 1) = top / R(8) * R(3); },
            "energy-weighted density between species");
}

template <RealScalar R> void all(const Files& file) {
    forms<R>(file);
    extreme_counts<R>(file);
    split_copies<R>();
    finite_input<R>(file);
    gates<R>(file);
    outcomes<R>(file);
    restarts<R>(file);
    unsymmetric_fock<R>();
    warnings<R>();
    preconditioner<R>();
    sums_of_the_run<R>();
    range<R>();
}
} // namespace

// Usage: test_response_limits FIXTURE ROHF_FIXTURE binary|256|512
int main(int argc, char** argv) {
    try {
        check(argc == 4, "wrong arguments");
        const std::string_view type = argv[3];
        const bool binary = type == "binary";
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue first = io::read_json_file(argv[1]), second = io::read_json_file(argv[2]);
        const Files file{first, second};
        if (binary) {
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

// The ROHF reference in semicanonical orbitals, the frozen core of all references and
// the amplitudes forbidden by symmetry. See docs/verification/cc.md, "Part D".
#include "../src/triples.hpp"
#include "handmade.hpp"
#include "molecule.hpp"

#include "mahoqc/cc/forbidden.hpp"
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/posthf/transform.hpp"

#include "../../linalg/tests/weak_orbital.hpp"

#include <algorithm>
#include <iomanip>
#include <limits>
#include <tuple>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::triples;
using enum scf::Method;

template <typename R> R eps() { return scalar_traits<R>::epsilon(); }
template <typename R> R rough() { return R(8) * math::sqrt(eps<R>()); }

// Three digits, for the tables of docs/verification/cc.md.
template <RealScalar R> std::string brief(const R& x) {
    const std::string all = format_decimal(x);
    const auto e = std::min(all.find('e'), all.size());
    return all.substr(0, std::min<std::size_t>(e, x < R(0) ? 5 : 4)) + all.substr(e);
}

template <RealScalar R> SolverOptions<R> tight() {
    SolverOptions<R> o;
    const bool quick = scalar_traits<R>::precision() <= 113;
    o.residual = o.energy_change = quick ? R(256) * eps<R>() : power_of_two<R>(-80);
    o.max_iterations = 300;
    return o;
}
// The first order in what the SCF and the solver leave.
template <RealScalar R> R first_order() {
    return R(16) * math::max(tight<R>().residual, scf::default_options<R>().orbital_gradient);
}

template <RealScalar R>
void refused(const Handmade<R>& m, const std::string& message, Index frozen = 0,
             ErrorKind kind = ErrorKind::numerical_failure, const std::string& location = {}) {
    try {
        m.make(Formulation::spin_orbital, frozen);
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location &&
                  std::string_view(e.what()).find(message) != std::string_view::npos,
              "wanted: " + message + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + message);
}
template <RealScalar R>
void bad_core(const Handmade<R>& m, const std::string& message, Index frozen = 1) {
    refused(m, message, frozen, ErrorKind::invalid_input, "cc.frozen_core");
}

// Handmade references ---------------------------------------------------------

// CC-EQ-026: each condition alone, just below and just above its limit. Five
// orbitals: 0, 1 closed, 2 open, 3, 4 virtual; L_s = 4.
template <RealScalar R> void stationarity() {
    const R limit = rough<R>() * R(4);
    struct Case {
        Index p, q;
        const char* name;
        int factor; // of the coupling in the norm
    };
    for (const Case& c : {Case{2, 3, "alpha open-virtual Fock block", 1},
                          Case{1, 2, "beta closed-open Fock block", 1},
                          Case{1, 3, "sum of the alpha and beta closed-virtual Fock blocks", 2}}) {
        Handmade<R> m(5, 3, 2, rohf);
        const R x = limit / R(c.factor);
        m.couple(c.p, c.q, R(x * R(7) / R(8)));
        const auto r = m.make();
        const R found =
            c.factor == 2 ? *r.checks.stationarity_sum : r.checks.stationarity[c.p == 2 ? 0 : 1];
        check(found == R(limit * R(7) / R(8)) && r.checks.stationarity_limit == limit &&
                  r.checks.stationarity_scale == R(4),
              "stationarity: measured");
        // f_ia of each spin alone: 2 is virtual for beta and occupied for alpha, so that a
        // coupling to it is inside a class of one spin and between those of the other.
        const std::array<R, 2> left{c.q == 2 ? R(0) : R(x * R(7) / R(8)),
                                    c.p == 2 ? R(0) : R(x * R(7) / R(8))};
        for (std::size_t s = 0; s < 2; ++s) {
            check(near<R>(r.checks.fock_coupling[s], left[s], R(R(32) * eps<R>())),
                  "the coupling f_ia of each spin");
        }
        m.couple(c.p, c.q, R(x * R(9) / R(8)));
        refused(m, c.name);
        // Before the step, the gap and the cut, all of which are bad here.
        m.exchange(0, 1, 2, R(1) / R(4));
        m.label({1, 1, 1, 1, 1});
        m.level(3, m.h(2, 2));
        m.level(1, m.h(0, 0));
        refused(m, c.name, 1);
    }
    // Opposite signs in f_cv cancel in the sum only. The interaction (0 i|i 3)
    // through the open orbital gives -x to alpha, h gives x / 2 to both.
    Handmade<R> m(5, 3, 2, rohf);
    // The closed orbital is the lowest one, and counts as well when it is frozen.
    m.exchange(0, 3, 2, R(1) / R(4));
    m.couple(0, 3, R(1) / R(8));
    for (const Index frozen : {0, 1}) {
        const auto r = m.make(Formulation::spin_orbital, frozen);
        check(*r.checks.stationarity_sum == R(0) && r.checks.fock_coupling[0] == R(1) / R(8) &&
                  r.checks.fock_coupling[1] == R(1) / R(8) &&
                  std::ssize(r.orbitals[0].frozen) == frozen,
              "the closed-virtual block of one spin does not vanish");
    }
    // The order of the three.
    m.couple(1, 3, R(1));
    m.couple(1, 2, R(1));
    m.couple(2, 3, R(1));
    refused(m, "alpha open-virtual");
    m.couple(2, 3, R(0));
    refused(m, "beta closed-open");
    m.couple(1, 2, R(0));
    refused(m, "sum of the alpha and beta");
}

// The step and its two tests, for one spin at a time: (p i|i q) with the open i
// changes f_pq of alpha only, and h added to it that of beta only.
template <RealScalar R> void step() {
    const auto couple = [](Handmade<R>& m, std::size_t s, Index p, Index q, Index open,
                           const R& x) {
        m.exchange(p, q, open, x);
        if (s == 1) {
            m.couple(p, q, x);
        }
    };
    for (const std::size_t s : {0U, 1U}) {
        const std::string spin = s == 0 ? "alpha " : "beta ";
        for (const auto& [p, q] : {std::pair<Index, Index>{0, 1}, {3, 4}}) {
            Handmade<R> m(5, 3, 2, rohf);
            couple(m, s, p, q, 2, R(1) / R(4));
            // Levels p, p + 1 with coupling -+1/4: p + 1/2 -+ sqrt(5)/4.
            const R low = R(static_cast<int>(p)) + R(1) / R(2) - math::sqrt(R(5)) / R(4);
            for (const bool labelled : {false, true}) {
                if (labelled) {
                    m.label({1, 1, 1, 1, 1}, true);
                }
                const auto r = m.make();
                const auto& e = r.orbitals[s].energies;
                check(near<R>(e(p), low, R(32) * eps<R>()) &&
                          r.orbitals[1 - s].energies(p) == R(static_cast<int>(p)) &&
                          r.space.spins[s].energies(p) == e(p) &&
                          near<R>(r.space.spins[s].fock(p, q), R(0), R(32) * eps<R>()),
                      "semicanonical energies of one spin");
                check(r.checks.semicanonical && r.checks.defect[1 - s] == R(0) &&
                          r.checks.defect[s] <= R(32) * eps<R>() &&
                          std::ssize(r.orbitals[s].labels) == (labelled ? 5 : 0),
                      "semicanonical checks of one spin");
            }
            // Different species are not mixed, and what is left is refused.
            m.label({1, 1, 1, 1, 1});
            refused(m, spin + "semicanonical reduction defect " +
                           format_decimal(math::sqrt(R(R(1) / R(8)))));
        }
        // The metric of the new orbitals: just at the limit before the step, so that
        // the rounding of some rotation exceeds it.
        Index found = 0;
        for (int k = 1; k <= 64; ++k) {
            Handmade<R> m(5, 3, 2, rohf);
            m.result.coefficients(0, 0) = R(1) + R(80) * eps<R>();
            couple(m, s, 0, 1, 2, R(R(k) / R(128)));
            try {
                const auto r = m.make();
                check(r.checks.semicanonical->metric[s] <= r.checks.metric_limit, "metric");
            } catch (const Error& e) {
                check(std::string_view(e.what()).find(
                          spin + "metric defect after the semicanonical step") !=
                          std::string_view::npos,
                      e.what());
                ++found;
            }
        }
        check(found > 0, spin + "metric after the step: never refused");
        // Two faults at once. Orbitals 0 to 2 are copies of one species and turn as before; 3
        // and 4 are coupled, but of two species, so that the reduction fails for every k.
        // The metric is judged before the reduction of its spin, alpha before beta.
        std::array<Index, 2> named{};
        for (int k = 1; k <= 64; ++k) {
            const auto faults = [&](std::optional<std::size_t> unreduced) -> std::string {
                Handmade<R> m(5, 3, 2, rohf);
                m.result.coefficients(0, 0) = R(1) + R(80) * eps<R>();
                couple(m, s, 0, 1, 2, R(R(k) / R(128)));
                if (unreduced) {
                    couple(m, *unreduced, 3, 4, 2, R(1) / R(4));
                }
                m.label({1, 1, 1, 1, 1});
                m.adapted.blocks.resize(3);
                m.adapted.blocks[0].copies = 3;
                m.result.labels[0] = {{0, 0, 0}, {0, 1, 0}, {0, 2, 0}, {1, 0, 0}, {2, 0, 0}};
                try {
                    m.make();
                } catch (const Error& e) {
                    return e.what();
                }
                return {};
            };
            const auto names = [](const std::string& text, const std::string& part) {
                return text.find(part) != std::string::npos;
            };
            const std::string metric = spin + "metric defect after the semicanonical step";
            const std::string reduction = " semicanonical reduction defect";
            const std::string alone = faults(std::nullopt), own = faults(s), other = faults(1 - s);
            const bool bad = names(alone, metric);
            check(bad ? own == alone : names(own, spin + reduction.substr(1)),
                  "metric before the reduction of its spin");
            if (s == 0) {
                check(bad ? other == alone : names(other, "beta" + reduction),
                      "metric of alpha before beta");
            } else {
                check(names(other, "alpha" + reduction), "reduction of alpha before beta");
            }
            ++named[bad ? 1 : 0];
        }
        check(named[0] > 0 && named[1] > 0, spin + "two faults: one of the two orders is not met");
    }
    // The limit is that of the spin itself. (3 2|2 3) = 64 lowers f_33 of alpha only
    // and h lifts it back, so that beta alone has a large block.
    for (const std::size_t s : {0U, 1U}) {
        Handmade<R> m(5, 3, 2, rohf);
        const R big(64);
        m.exchange(3, 3, 2, big);
        m.h(3, 3) = R(3) + big;
        const auto clean = m.make();
        const auto& limit = clean.checks.semicanonical->reduction_limit;
        check(limit[1] > R(8) * limit[0], "limits of two spins");
        const R x = R(4) * limit[0]; // beyond the limit of alpha, within that of beta
        couple(m, s, 0, 1, 2, x);
        m.label({1, 1, 1, 1, 1});
        if (s == 0) {
            refused(m, "alpha semicanonical reduction defect");
        } else {
            check(m.make().checks.defect[1] > limit[0], "beta within its own limit");
        }
        check(clean.checks.stationarity_scale == R(3) + big, "L_s is that of both spins");
    }
    {
        // The same with the large block in alpha: the defect of beta is refused.
        Handmade<R> m(5, 3, 2, rohf);
        m.exchange(3, 3, 2, R(-64));
        const auto clean = m.make();
        const auto& limit = clean.checks.semicanonical->reduction_limit;
        check(limit[0] > R(8) * limit[1], "limits of two spins, alpha large");
        couple(m, 1, 0, 1, 2, R(R(4) * limit[1]));
        m.label({1, 1, 1, 1, 1});
        refused(m, "beta semicanonical reduction defect");
    }
    // Beta without electrons: its virtual block is reduced and tested.
    {
        Handmade<R> m(4, 1, 0, rohf);
        couple(m, 1, 1, 2, 0, R(1) / R(4));
        check(!m.make().checks.gap[1], "beta without electrons");
        m.label({1, 1, 1, 1});
        refused(m, "beta semicanonical reduction defect");
    }
    // One electron in one orbital.
    {
        Handmade<R> m(1, 1, 0, rohf);
        m.level(0, R(-7));
        const auto r = m.make();
        check(r.orbitals[0].energies(0) == R(-7) && r.orbitals[1].energies(0) == R(-7) &&
                  r.space.spins[0].fock(0, 0) == R(-7) && r.space.spins[1].fock(0, 0) == R(-7) &&
                  r.space.spins[0].counts().occupied == 1 &&
                  r.space.spins[1].counts().virtuals == 1 && !r.checks.gap[0] && !r.checks.gap[1] &&
                  r.checks.scale == R(7),
              "one orbital");
    }
    // Alpha has no virtual orbital and no gap, but its block is reduced and tested,
    // and the core is chosen from the result: (1 3|3 2) couples two open orbitals.
    {
        Handmade<R> m(4, 4, 1, rohf);
        m.exchange(1, 2, 3, R(8));
        const auto r = m.make(Formulation::spin_orbital, 1);
        const R low = R(3) / R(2) - math::sqrt(R(R(1) / R(4) + R(64)));
        check(!r.checks.gap[0] && r.checks.gap[1] && r.checks.freeze_gap[0] &&
                  near<R>(r.orbitals[0].energies(0), low, R(256) * eps<R>()) &&
                  r.orbitals[1].energies(0) == R(0) && !r.checks.freeze_gap[1],
              "alpha without virtual orbitals");
        // L is that of the new energies, L_s that of the diagonal before the step.
        check(r.checks.stationarity_scale == R(3) &&
                  near<R>(r.checks.scale, R(R(3) - low), R(256) * eps<R>()),
              "scale of the semicanonical energies");
        const auto &a = r.space.spins[0].frozen_density, &b = r.space.spins[1].frozen_density;
        check(a(1, 1) > R(2) / R(5) && a(2, 2) > R(2) / R(5) && a(0, 0) == R(0) &&
                  b(0, 0) == R(1) && b(1, 1) == R(0) && r.space.spins[1].occupied.columns() == 0,
              "two different cores");
        m.label({1, 1, 1, 1});
        refused(m, "alpha semicanonical reduction defect", 1);
    }
    // An ill-conditioned overlap widens the limit of the metric, 8 e sqrt(2^16) here, and
    // not that of the reduction, whose operator is over orthonormal orbitals.
    {
        Handmade<R> m(5, 3, 2, rohf);
        const auto plain = m.make();
        m.result.overlap_eigenvalues(0) = power_of_two<R>(-16);
        const auto clean = m.make();
        const auto& limit = clean.checks.semicanonical->reduction_limit;
        check(clean.checks.metric_limit == R(2048) * eps<R>() &&
                  clean.checks.metric_limit > R(8) * plain.checks.metric_limit &&
                  limit == plain.checks.semicanonical->reduction_limit,
              "limits with an ill-conditioned overlap");
        couple(m, 0, 0, 1, 2, R(R(3) / R(2) * limit[0]));
        m.label({1, 1, 1, 1, 1});
        check(R(R(3) / R(2) * limit[0]) < clean.checks.metric_limit, "between the two limits");
        refused(m, "alpha semicanonical reduction defect");
        // Eigenvalues that cannot be those of the result give no limit.
        for (const R& bad : {R(-1), R(0), R(m.result.cutoff / R(2)), R(2),
                             R(scalar_traits<R>::largest() * R(2))}) {
            m.result.overlap_eigenvalues(0) = bad;
            refused(m, "the overlap spectrum gives no metric limit");
        }
    }
    // The weak orbital, occupied, before and after the step. h = -S w w^T S has the elements
    // -+d/2; it gives the energies -1 and 0.
    const mahoqc::test::WeakOrbital<R> weak;
    for (const auto method : {rhf, uhf, rohf}) {
        Handmade<R> m(2, 1, method == rohf ? 0 : 1, method);
        m.overlap = weak.overlap.clone();
        m.result.coefficients = weak.vectors.clone();
        m.h(0, 0) = m.h(1, 1) = -weak.d / R(2);
        m.h(0, 1) = m.h(1, 0) = weak.d / R(2);
        const auto energies = [] {
            linalg::Vector<R> x(2);
            x(0) = R(-1);
            return x;
        };
        m.result.orbital_energies = energies();
        m.result.overlap_eigenvalues = linalg::Vector<R>(2);
        for (Index i = 0; i < 2; ++i) {
            m.result.overlap_eigenvalues(i) = weak.spectrum(i);
        }
        if (method == uhf) {
            m.result.unrestricted->coefficients_beta = weak.vectors.clone();
            m.result.unrestricted->orbital_energies_beta = energies();
        }
        const auto r = m.make();
        const R limit = r.checks.metric_limit;
        // SCF-EQ-113 allows the accurate product 0.19 of the limit.
        check(limit > R(2360) * eps<R>() && r.checks.metric[0] <= limit / R(5) &&
                  r.checks.metric[1] <= limit / R(5),
              "metric of the weak orbital");
        check(r.checks.semicanonical.has_value() == (method == rohf) &&
                  (method != rohf || (r.checks.semicanonical->metric[0] <= limit / R(5) &&
                                      r.checks.semicanonical->metric[1] <= limit / R(5))),
              "metric of the weak orbital after the step");
        check(mahoqc::test::written_defect<R>(m.overlap, m.result.coefficients, 0) > R(5) / R(2) * limit,
              "the written product shows no loss: the test is empty");
    }
    // Virtual orbitals (3 +- 4) / sqrt(2), with every element of F over 3 and 4 near the
    // largest number for one spin and zero for the other: C^T F C of that spin overflows.
    for (const std::size_t s : {0U, 1U}) {
        Handmade<R> m(5, 3, 2, rohf);
        const R half = math::sqrt(R(R(1) / R(2)));
        const R large = scalar_traits<R>::largest() / R(8) * R(6);
        for (const auto& [p, q] : {std::pair<Index, Index>{3, 3}, {3, 4}, {4, 4}}) {
            m.h(p, q) = m.h(q, p) = R(0);
            m.exchange(p, q, 2, s == 0 ? R(-large) : large);
            if (s == 1) {
                m.couple(p, q, large);
            }
        }
        m.result.coefficients(3, 3) = m.result.coefficients(4, 3) = half;
        m.result.coefficients(3, 4) = half;
        m.result.coefficients(4, 4) = -half;
        refused(m, s == 0 ? "nonfinite alpha Fock matrix" : "nonfinite beta Fock matrix");
    }
    // Virtual orbitals (12 -5) / 13 and (5 12) / 13 with F = (120 119; 119 -120) t: the diagonal
    // elements vanish and 169 t between them is too large, which only the step itself notices.
    for (const std::size_t s : {0U, 1U}) {
        Handmade<R> m(5, 3, 2, rohf);
        const R t = scalar_traits<R>::largest() / R(160);
        for (const auto& [p, q, factor] :
             {std::tuple<Index, Index, int>{3, 3, 120}, {3, 4, 119}, {4, 4, -120}}) {
            const R x = R(factor) * t;
            m.couple(p, q, s == 0 ? R(0) : x);
            m.exchange(p, q, 2, s == 0 ? R(-x) : x);
        }
        auto& c = m.result.coefficients;
        c(3, 3) = c(4, 4) = R(12) / R(13);
        c(3, 4) = R(5) / R(13);
        c(4, 3) = -c(3, 4);
        refused(m, s == 0 ? "alpha semicanonical step" : "beta semicanonical step");
    }
    // Conditions and limits do not use the energies of the Roothaan operator.
    Handmade<R> m(5, 3, 2, rohf);
    for (Index p = 0; p < 5; ++p) {
        m.result.orbital_energies(p) = R(static_cast<int>(1000 - p));
    }
    const auto r = m.make(Formulation::automatic, 1);
    check(r.checks.scale == R(4) && *r.checks.gap[0] == R(1) && *r.checks.freeze_gap[1] == R(1) &&
              r.space.gap_limit == R(rough<R>() * R(4)) && !r.space.closed_shell,
          "energies of the Roothaan operator are not used");
}

// The scale of the reduction limit is tested itself. The reduction is exact, but the norm of
// both blocks leaves the range: two large levels in one class give NaN, one in each infinity.
template <RealScalar R> void reduction_scale() {
    const R top = scalar_traits<R>::largest(), huge = top / R(4) * R(3);
    const auto pair = [](Index alpha, const R& x) {
        Handmade<R> m(2, alpha, 0, rohf);
        m.level(0, -x);
        m.level(1, x);
        return m;
    };
    const std::string text = "CCSD reference: nonfinite limit of the ",
                      defect = " semicanonical reduction defect";
    refused(pair(2, huge), text + "alpha" + defect); // NaN
    refused(pair(1, huge), text + "alpha" + defect); // infinite
    // The same levels with a norm inside the range are accepted, with the limit of that norm.
    const R x = top / R(4), a = R(64) * eps<R>() / (R(1) - R(2) * eps<R>());
    const auto r = pair(2, x).make();
    for (const R& limit : r.checks.semicanonical->reduction_limit) {
        check(near<R>(limit / a / x, math::sqrt(R(2)), R(64) * eps<R>()),
              "limit of the reduction with large levels");
    }
    // The scale comes before the comparison, which a defect above the limit of 1 would fail.
    const auto small = coupled_levels<R>(x).make();
    check(small.checks.defect[0] > R(3) * a, "no defect of coupled levels: the test is empty");
    refused(coupled_levels<R>(huge), text + "alpha" + defect);
    // Beta alone: orbital 2 is open, and an exchange with it takes the two levels out of alpha.
    Handmade<R> nan(5, 3, 2, rohf), infinite(5, 3, 2, rohf);
    for (const Index p : {3, 4}) {
        nan.h(p, p) = huge;
        nan.exchange(p, p, 2, huge);
    }
    refused(nan, text + "beta" + defect);
    infinite.h(0, 0) = -top / R(16) * R(7);          // twice it is the energy
    infinite.exchange(2, 2, 2, top / R(16) * R(15)); // (2 2|2 2) acts on beta alone
    refused(infinite, text + "beta" + defect);
}

template <RealScalar R> void gaps_and_cuts() {
    for (const std::size_t s : {0U, 1U}) {
        const std::string spin = s == 0 ? "alpha " : "beta ";
        Handmade<R> m(5, 3, 2, rohf);
        const Index o = s == 0 ? 3 : 2;
        m.level(1, m.h(0, 0)); // also a bad cut, which comes later
        m.level(o, m.h(o - 1, o - 1));
        refused(m, spin + "gap 0", 1);
    }
    {
        Handmade<R> m(5, 3, 2, rohf);
        m.level(1, R(0)); // both spins
        bad_core(m, "alpha frozen core of 1: gap 0");
    }
    for (const auto method : {uhf, rohf}) {
        const auto finish = [method](Handmade<R>& m) {
            if (method == uhf) {
                m.settle();
            }
        };
        for (const std::size_t s : {0U, 1U}) {
            const std::string spin = s == 0 ? "alpha " : "beta ";
            // Levels 0 and 1 of the spin s are `apart`; the exchange with the open
            // orbital 2 lowers level 0 of alpha by 1/2, so that those of the other
            // spin are not.
            const auto levels = [&](const R& apart) {
                Handmade<R> m(5, 3, 2, method);
                m.exchange(0, 0, 2, R(1) / R(2));
                m.h(2, 2) = R(3);
                m.h(3, 3) = R(6);
                m.h(1, 1) = s == 0 ? R(apart - R(1) / R(2)) : apart;
                finish(m);
                return m;
            };
            const ScfReference<R> clear = levels(R(1) / R(4)).make(Formulation::spin_orbital, 1);
            check(*clear.checks.freeze_gap[s] == R(1) / R(4) &&
                      *clear.checks.freeze_gap[1 - s] == (s == 0 ? R(1) : R(3)) / R(4),
                  "freeze gaps");
            // For s = 0 the lowest level of beta is orbital 1, that of alpha orbital 0.
            const Index core = s == 0 ? 1 : 0;
            check(clear.space.spins[0].frozen_density(0, 0) == R(1) &&
                      clear.space.spins[1].frozen_density(core, core) == R(1) &&
                      clear.space.spins[1].occupied(1 - core, 0) != R(0),
                  "each spin has its own core");
            const R g = clear.space.gap_limit;
            levels(R(g * R(9) / R(8))).make(Formulation::spin_orbital, 1);
            const Handmade<R> close = levels(R(g * R(7) / R(8)));
            bad_core(close, spin + "frozen core of 1: gap ");
            // No cut, no refusal.
            for (const Index all : {0, 2}) {
                const auto free = close.make(Formulation::spin_orbital, all);
                check(!free.checks.freeze_gap[1] &&
                          free.checks.freeze_gap[0].has_value() == (all == 2),
                      "no cut, no gap");
            }

            // Orbitals 0, 1 are one copy, 2 is a species of its own, 3 is open. The
            // copy is the lowest of the spin s only.
            Handmade<R> m(6, 4, 3, method);
            m.label({2, 1, 1, 1, 1});
            m.h(1, 1) = R(0);
            m.h(3, 3) = R(3);
            m.h(4, 4) = R(6);
            m.h(5, 5) = R(7);
            if (s == 0) {
                m.exchange(0, 0, 3, R(1) / R(2));
                m.exchange(1, 1, 3, R(1) / R(2));
                m.h(2, 2) = R(-1) / R(4);
            } else {
                m.exchange(2, 2, 3, R(1) / R(2));
                m.h(2, 2) = R(1) / R(4);
            }
            finish(m);
            // Its two levels coincide: the split is named, not the gap.
            bad_core(m, spin + "frozen core of 1 splits a symmetry copy");
            // The first spin that fails is named; one copy frozen is no split.
            if (s == 0) {
                bad_core(m, "beta frozen core of 2 splits a symmetry copy", 2);
            } else {
                bad_core(m, "alpha frozen core of 2 splits a symmetry copy", 2);
            }
            const auto whole = m.make(Formulation::spin_orbital, 3);
            check(whole.orbitals[0].frozen == std::vector<Index>{0, 1, 2} &&
                      whole.orbitals[1].frozen.size() == 3 && !whole.checks.freeze_gap[1] &&
                      whole.space.spins[0].counts().occupied == 1 &&
                      whole.space.spins[1].counts().occupied == 0,
                  "all closed orbitals frozen");
        }
    }
    // The cut is held against g, not d: levels 2 d apart, and the virtual pair gives
    // r = sqrt(2) d, so that d < 2 d < 4 r while the other gaps are near 1.
    {
        const R d = rough<R>() * R(4);
        Handmade<R> m(5, 3, 2, uhf);
        m.level(1, R(2) * d);
        m.couple(3, 4, d);
        const auto free = m.make();
        const auto& c = free.checks;
        const R cut = free.orbitals[0].energies(1) - free.orbitals[0].energies(0);
        for (std::size_t s = 0; s < 2; ++s) {
            check(c.resolution == d && d < cut &&
                      near<R>(c.defect[s], R(d * math::sqrt(R(2))), R(d / R(64))) &&
                      cut < R(4) * c.defect[s] && *c.gap[s] > R(2) * free.space.gap_limit &&
                      c.stationarity[s] == R(0),
                  "cut between d and 4 r");
        }
        bad_core(m, "alpha frozen core of 1: gap ");
    }
    // The range comes before the SCF record is judged, and needs no orbitals.
    Handmade<R> m(5, 3, 2, rohf);
    m.result.history.back().energy_change = R(1);
    for (const Index count : {-1, 3}) {
        bad_core(m, "frozen core of " + std::to_string(count) + " orbitals is not in 0 to 2",
                 count);
        fails([&] { check_frozen_core(count, 3, 2); }, ErrorKind::invalid_input,
              "is not in 0 to 2");
    }
    check_frozen_core(2, 3, 2);
    refused(m, "SCF energy change", 2);
    // Metric of the SCF orbitals before the conditions of the determinant.
    m.result.history.back().energy_change = R(0);
    m.couple(2, 3, R(1));
    m.result.coefficients(0, 0) = R(1) + R(128) * eps<R>();
    refused(m, "alpha metric defect ");
    // Labels and group come together.
    Handmade<R> l(5, 3, 2, rohf);
    l.label({1, 1, 1, 1, 1});
    l.adapted.blocks.clear();
    refused(l, "inconsistent SCF data", 0, ErrorKind::internal_error);
    l.label({1, 1, 1, 1, 1});
    l.adapted.blocks.pop_back();
    refused(l, "inconsistent SCF data", 0, ErrorKind::internal_error);
    // Labels are whole copies inside the classes for every method, although RHF and
    // UHF are not rotated. Every species named here exists.
    const auto bad = [](const Handmade<R>& x) {
        refused(x, "inconsistent SCF data", 0, ErrorKind::internal_error);
    };
    for (const auto method : {rhf, uhf, rohf}) {
        const Index a = method == rhf ? 2 : 3;
        Handmade<R> x(5, a, 2, method);
        x.level(4, R(3)); // the two rows of the last copy
        x.label({1, 1, 1, 2});
        x.make();
        const std::size_t last = method == uhf ? 1 : 0;
        std::swap(x.result.labels[last][3], x.result.labels[last][4]);
        bad(x);
        x.label({1, 1, 1, 1, 1}, true);
        x.make();
        x.result.labels[last][4].copy = 3;
        bad(x);
        x.label({1, 2, 2}); // across 2: closed for ROHF, beta for UHF
        bad(x);
        if (method != rhf) {
            x.label({1, 1, 2, 1}); // across 3
            bad(x);
        }
    }
}

// What check_forbidden() refuses before it looks at an amplitude, also without a
// group, and that nothing else is refused then.
template <RealScalar R> void forbidden_arguments() {
    Handmade<R> m(5, 3, 2, uhf);
    const auto wrong = [](const Amplitudes<R>& t, const ScfReference<R>& r,
                          const WorkingGroup<R>& group) {
        fails([&] { check_forbidden(t, r, group); }, ErrorKind::internal_error,
              "cc forbidden amplitudes: inconsistent data");
    };
    const auto plain = m.make();
    Amplitudes<R> t({3, 2}, {2, 3});
    check(!check_forbidden(t, plain, {}), "no group: null");
    t.singles(alpha)(0, 0) = R(R(0) / R(0));
    check(!check_forbidden(t, plain, {}), "no group: the amplitudes are not read");
    wrong(Amplitudes<R>({2, 3}, {2, 3}), plain, {});
    wrong(Amplitudes<R>({3, 2}, {3, 2}), plain, {});
    wrong(Amplitudes<R>({3, 1}, {2, 3}), plain, {});
    wrong(Amplitudes<R>({3, 2}, {2, 2}), plain, {});
    // Another form with the same numbers of orbitals.
    const Handmade<R> even(4, 2, 2, rhf);
    const OrbitalCounts two{2, 2};
    wrong(Amplitudes<R>(two), even.make(Formulation::spin_orbital), {});
    wrong(Amplitudes<R>(two, two), even.make(Formulation::closed_shell), {});
    check(!check_forbidden(Amplitudes<R>(two), even.make(Formulation::closed_shell), {}),
          "no group, closed shell: null");
    m.label({1, 1, 1, 1, 1});
    wrong(t, plain, {&m.adapted, nullptr});
    wrong(t, plain, {nullptr, &m.catalogue});
    wrong(t, plain, {&m.adapted, &m.catalogue});
    // A reference with labels and a group that was forgotten.
    auto labelled = m.make();
    wrong(t, labelled, {});
    auto one = m.make();
    one.orbitals[1].labels.clear();
    wrong(t, one, {});
    labelled.orbitals[0].labels.clear();
    wrong(t, labelled, {});
}

// Molecules ------------------------------------------------------------------

template <RealScalar R> Solution<R> run(const Molecular<R>& m, const ScfReference<R>& r) {
    return solve(r.space, m.backend, tight<R>());
}
template <RealScalar R>
void same(const std::string& name, const Solution<R>& a, const Solution<R>& b, const R& limit) {
    const R off = b.energy.total() - a.energy.total();
    std::cout << scalar_traits<R>::name << ' ' << name << ": " << brief<R>(a.total_energy)
              << " correlation difference " << format_decimal(off) << " limit "
              << format_decimal(limit) << '\n';
    check(math::abs(off) <= limit && near<R>(a.total_energy, b.total_energy, limit) &&
              near<R>(a.energy.same_spin, b.energy.same_spin, limit) &&
              near<R>(a.energy.opposite_spin, b.energy.opposite_spin, limit) &&
              near<R>(a.energy.singles, b.energy.singles, limit),
          name + ": energies differ");
}
// The triples of two solutions of the same molecule.
template <RealScalar R>
void same_triples(const std::string& name, const TriplesCorrection<R>& a,
                  const TriplesCorrection<R>& b, const R& limit) {
    std::cout << scalar_traits<R>::name << ' ' << name << ": triples " << brief<R>(a.correction)
              << " Fock part " << brief<R>(a.fock) << " difference "
              << format_decimal(R(b.correction - a.correction)) << '\n';
    check(near<R>(a.correction, b.correction, limit) && near<R>(a.connected, b.connected, limit) &&
              near<R>(a.singles, b.singles, limit) && near<R>(a.fock, b.fock, limit) &&
              near<R>(a.total_energy, b.total_energy, limit),
          name + ": triples differ");
}
template <RealScalar R>
void same_levels(const std::string& name, const ScfReference<R>& a, const ScfReference<R>& b,
                 const R& limit) {
    for (std::size_t s = 0; s < 2; ++s) {
        const auto &x = a.orbitals[s].energies, &y = b.orbitals[s].energies;
        check(x.size() == y.size(), name + ": orbitals");
        for (Index p = 0; p < x.size(); ++p) {
            check(near<R>(x(p), y(p), limit), name + ": orbital energies differ");
        }
        check(a.checks.gap[s].has_value() == b.checks.gap[s].has_value() &&
                  a.checks.freeze_gap[s].has_value() == b.checks.freeze_gap[s].has_value(),
              name + ": gaps");
    }
}
// What the semicanonical step leaves, against its limit, and that f is diagonal in
// both blocks of the space.
template <RealScalar R> void step_quality(const std::string& name, const ScfReference<R>& r) {
    const auto& c = r.checks;
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& x = r.space.spins[s];
        const Index o = x.counts().occupied;
        for (Index q = 0; q < x.energies.size(); ++q) {
            for (Index p = 0; p < x.energies.size(); ++p) {
                if ((p < o) == (q < o)) {
                    check(math::abs(R(x.fock(p, q) - (p == q ? x.energies(p) : R(0)))) <=
                              c.semicanonical->reduction_limit[s],
                          name + ": not semicanonical");
                }
            }
        }
        std::cout << scalar_traits<R>::name << " step | " << name << (s == 0 ? " alpha" : " beta")
                  << " | r " << brief<R>(c.defect[s]) << " limit "
                  << brief<R>(c.semicanonical->reduction_limit[s]) << " | metric "
                  << brief<R>(c.semicanonical->metric[s]) << " limit " << brief<R>(c.metric_limit)
                  << " | coupling " << brief<R>(c.fock_coupling[s]) << '\n';
    }
}

template <RealScalar R>
Matrix<R> product(linalg::ConstMatrixView<R> a, linalg::Transpose ta, linalg::ConstMatrixView<R> b,
                  linalg::Transpose tb) {
    using linalg::Transpose;
    Matrix<R> out(ta == Transpose::none ? a.rows() : a.columns(),
                  tb == Transpose::none ? b.columns() : b.rows());
    linalg::multiply(ta, tb, R(1), a, b, R(0), out.view());
    return out;
}

// The same determinant from orbitals rotated inside each class of ROHF: closed and
// virtual ones for BeH, also two open ones of different energy for triplet LiH.
template <RealScalar R> void rotated_classes(const std::string& molecule) {
    Molecular<R> m(recipe(molecule));
    const auto before = m.make(Formulation::spin_orbital, 0),
               core = m.make(Formulation::spin_orbital, 1);
    step_quality(molecule, before);
    check(before.checks.fock_coupling[0] > R(1) / R(1000), molecule + ": f_ia does not vanish");
    const Index a = m.problem.n_alpha, b = m.problem.n_beta;
    Matrix<R>& c = m.result.coefficients;
    const auto turn = [&](Index p, Index q) { // (3, 4, 5)
        for (Index mu = 0; mu < c.rows(); ++mu) {
            const R x = c(mu, p), y = c(mu, q);
            c(mu, p) = (R(3) * x + R(4) * y) / R(5);
            c(mu, q) = (R(3) * y - R(4) * x) / R(5);
        }
    };
    const Matrix<R> old = c.clone();
    for (const auto& [from, to] : {std::pair{Index(0), b}, {b, a}, {a, c.columns()}}) {
        for (Index p = from; p + 1 < to; ++p) {
            turn(p, p + 1);
        }
        for (Index p = from; p < to && to - from > 1; ++p) { // no column is an old one
            R change(0);
            for (Index mu = 0; mu < c.rows(); ++mu) {
                change =
                    math::max(change, R(math::abs(R(math::abs(c(mu, p)) - math::abs(old(mu, p))))));
            }
            check(change > R(1) / R(100), molecule + ": not rotated");
        }
    }
    // The classes are still those of the determinant: closed orbitals are occupied in
    // both spins, open ones in alpha only, virtual ones in neither.
    const auto& open = m.result.restricted_open.value();
    const std::array<const Matrix<R>*, 2> density{&open.density_alpha, &open.density_beta};
    using enum linalg::Transpose;
    const Matrix<R> sc = product<R>(m.problem.overlap, none, c, none);
    for (std::size_t s = 0; s < 2; ++s) {
        const Matrix<R> right = product<R>(*density[s], none, sc, none);
        const Matrix<R> number = product<R>(sc, transpose, right, none);
        for (Index q = 0; q < c.columns(); ++q) {
            for (Index p = 0; p < c.columns(); ++p) {
                check(near<R>(number(p, q), R(p == q && p < (s == 0 ? a : b) ? 1 : 0),
                              R(4096) * eps<R>()),
                      molecule + ": the rotation leaves its class");
            }
        }
    }
    std::array<R, 2> correlation;
    for (const Index frozen : {0, 1}) {
        const std::string name = molecule + ", rotated classes, core " + std::to_string(frozen);
        const auto after = m.make(Formulation::spin_orbital, frozen);
        const auto& first = frozen == 0 ? before : core;
        same_levels<R>(name, first, after, R(R(4096) * eps<R>()));
        const auto s = run(m, first);
        const auto t = run(m, after);
        same<R>(name, s, t, first_order<R>());
        same_triples<R>(name, triples(first.space, m.backend, s, tight<R>()),
                        triples(after.space, m.backend, t, tight<R>()), first_order<R>());
        correlation[static_cast<std::size_t>(frozen)] = s.energy.total();
    }
    check(math::abs(R(correlation[0] - correlation[1])) > R(1) / R(100000),
          molecule + ": the core is correlated");
}

// The lowest root of the active electrons over the core of RHF.
template <RealScalar R> R full_ci(const Molecular<R>& m, const ScfReference<R>& r) {
    const auto& c = m.result.coefficients;
    const auto& orbitals = r.orbitals[0];
    const Index k = c.rows(), n = std::ssize(orbitals.active), f = std::ssize(orbitals.frozen);
    Matrix<R> active(k, n), core(k, f);
    for (Index mu = 0; mu < k; ++mu) {
        for (Index p = 0; p < n; ++p) {
            active(mu, p) = c(mu, orbitals.active[static_cast<std::size_t>(p)]);
        }
        for (Index p = 0; p < f; ++p) {
            core(mu, p) = c(mu, orbitals.frozen[static_cast<std::size_t>(p)]);
        }
    }
    const auto count = static_cast<std::size_t>(n);
    const ci::ActiveOrbitals space{
        std::vector(count, ci::OrbitalClass::active), std::vector<ci::LabelCode>(count, 0), {0}};
    const auto integrals = posthf::transform_active<R>(m.problem, active.view(), 512);
    const ci::DenseTwoElectron<R> source(n, integrals.unique.view());
    const auto ham = ci::inactive_fock<R>(m.problem, core.view(), active.view(), source,
                                          bool(m.options.prepare));
    const ci::StringSpace a(space, m.problem.n_alpha - f), b(space, m.problem.n_beta - f);
    const ci::CiSpace determinants(a, b, ci::Model::fci, m.problem.n_alpha - m.problem.n_beta, 0);
    const ci::ReplacementTable ta(a, determinants.alpha_groups()),
        tb(b, determinants.beta_groups());
    ci::SolverOptions<R> o;
    o.solver = ci::Solver::dense;
    return ci::solve_block<R>(determinants, {ta, tb}, ham, o).roots.values(0);
}

template <RealScalar R> void special_cases() {
    { // One electron: no beta electron, no correlation.
        const Molecular<R> m(recipe("h2+"));
        const auto s = run(m, m.reference);
        // What is left of f_ia enters in second order.
        check(math::abs(s.energy.total()) <= R(16) * eps<R>() && s.energy.same_spin == R(0) &&
                  s.energy.opposite_spin == R(0) &&
                  near<R>(s.total_energy, m.result.total, R(R(16) * eps<R>())) &&
                  m.reference.checks.gap[0] && !m.reference.checks.gap[1] &&
                  m.reference.space.spins[1].counts().occupied == 0,
              "one electron");
        step_quality("h2+", m.reference);
    }
    { // Alpha has no virtual orbital; beta keeps singles, whose f_ia vanishes here.
        const Molecular<R> m(recipe("heh-full"));
        const auto s = run(m, m.reference);
        check(!m.reference.checks.gap[0] && m.reference.checks.gap[1] &&
                  m.reference.space.spins[0].counts().virtuals == 0 &&
                  math::abs(s.energy.total()) <= first_order<R>(),
              "alpha without virtual orbitals");
        step_quality("heh-full", m.reference);
    }
    if (scalar_traits<R>::precision() <= 113) { // One determinant by two methods.
        const Molecular<R> r(recipe("n")), u(recipe("n"), Setup{uhf, 1});
        check(near<R>(r.result.total, u.result.total, first_order<R>()), "n: one determinant");
        // The spaces first: C C^T of the occupied orbitals of each spin over the same
        // functions. Each is off by the first order in what its SCF leaves.
        using enum linalg::Transpose;
        for (std::size_t s = 0; s < 2; ++s) {
            const auto occupied = [&](const Matrix<R>& c) {
                const auto o =
                    c.block(0, 0, c.rows(), s == 0 ? r.problem.n_alpha : r.problem.n_beta);
                return product<R>(o, none, o, transpose);
            };
            const Matrix<R> x = occupied(r.result.coefficients),
                            y = occupied(s == 0 ? u.result.coefficients
                                                : u.result.unrestricted->coefficients_beta);
            R largest(0);
            for (Index q = 0; q < x.columns(); ++q) {
                for (Index p = 0; p < x.rows(); ++p) {
                    largest = math::max(largest, R(math::abs(R(x(p, q) - y(p, q)))));
                }
            }
            std::cout << scalar_traits<R>::name << " n, occupied space of ROHF and UHF, spin " << s
                      << ": " << brief<R>(largest) << " limit " << brief<R>(first_order<R>())
                      << '\n';
            check(largest <= first_order<R>(), "n: ROHF and UHF occupy different spaces");
        }
        for (const Index frozen : {0, 1}) {
            const auto x = r.make(Formulation::spin_orbital, frozen),
                       y = u.make(Formulation::spin_orbital, frozen);
            same_levels<R>("n, ROHF and UHF", x, y, first_order<R>());
            same<R>("n, ROHF and UHF, core " + std::to_string(frozen), run(r, x), run(u, y),
                    first_order<R>());
        }
    }
    { // Two active electrons over a frozen pair, in both formulations; no electron.
        const Molecular<R> m(recipe("lih"));
        const auto one = m.make(Formulation::closed_shell, 1);
        const auto a = run(m, one), b = run(m, m.reference);
        same<R>("lih, core 1, formulations", a, b, first_order<R>());
        const R off = a.total_energy - full_ci(m, one);
        std::cout << scalar_traits<R>::name << " lih, core 1, full CI: " << format_decimal(off)
                  << '\n';
        check(math::abs(off) <= first_order<R>() && a.energy.total() < R(-1) / R(1000),
              "lih: full CI over the core");
        for (const auto form : {Formulation::closed_shell, Formulation::spin_orbital}) {
            const auto none = m.make(form, 2);
            const auto s = run(m, none);
            check(s.energy.total() == R(0) && s.total_energy == m.result.total &&
                      !none.checks.freeze_gap[0] && none.checks.gap[0],
                  "all occupied orbitals frozen");
        }
    }
}

template <RealScalar R>
void forbidden_quality(const std::string& name, const ForbiddenAmplitudes<R>& f) {
    std::cout << scalar_traits<R>::name << " forbidden | " << name << " | singles "
              << brief<R>(f.singles) << " doubles " << brief<R>(f.doubles) << " limit "
              << brief<R>(f.limit) << '\n';
}

// The one species of C3 whose partners are complex conjugates.
template <RealScalar R> std::size_t pair_species(const std::string& name, const Molecular<R>& m) {
    const auto& blocks = m.symmetric->adapted.blocks;
    check(!m.symmetric->descended && blocks.size() == 2, name + ": the group is not final");
    const std::size_t e = blocks[0].paired ? 0 : 1;
    check(blocks[e].paired && blocks[e].dimension == 2 && blocks[e].copies == 3 &&
              !blocks[1 - e].paired && blocks[1 - e].dimension == 1,
          name + ": species");
    return e;
}

// Between two copies of such a pair f is x on the rows (0, 0) and (1, 1), y on (0, 1)
// and -y on (1, 0). A rotation of the two rows of one copy commutes with the group and
// turns x + iy, whose phase the SCF leaves arbitrary; |x + iy| is not. This turns the
// second of the two virtual copies so that x = 0. Without the flag of the pair only x
// is seen, so that a reference made from these orbitals then keeps the whole coupling
// and is refused, whatever the SCF returned. The orbitals of ROHF are common to both
// spins, and their labels and energies are unchanged. Between virtual orbitals the
// operator of ROH-EQ-002 is (3 f_alpha - f_beta) / 2, as B = f_beta - f_alpha, and
// diagonal: beta has three times the coupling of alpha and needs the same turn.
template <RealScalar R> void turn_pair(const std::string& name, Molecular<R>& m) {
    const std::size_t e = pair_species(name, m);
    Matrix<R>& c = m.result.coefficients;
    std::vector<Index> copies;
    for (Index p = m.problem.n_alpha; p < c.columns(); ++p) {
        const auto& label = m.result.labels[0][static_cast<std::size_t>(p)];
        if (label.species == e && label.row == 0) {
            copies.push_back(p);
        }
    }
    check(copies.size() == 2, name + ": two virtual copies of the pair");
    const auto& open = m.result.restricted_open.value();
    const auto fock = scf::spin_fock<R>(m.problem, rohf, open.density_alpha, open.density_beta,
                                        bool(m.options.prepare));
    const auto coupling = [&](const Matrix<R>& f, Index row, Index column) {
        R sum(0);
        for (Index nu = 0; nu < c.rows(); ++nu) {
            for (Index mu = 0; mu < c.rows(); ++mu) {
                sum += c(mu, copies[0] + row) * f(mu, nu) * c(nu, copies[1] + column);
            }
        }
        return sum;
    };
    const R x = coupling(fock.alpha, 0, 0), y = coupling(fock.alpha, 0, 1),
            size = math::sqrt(R(x * x + y * y));
    std::cout << scalar_traits<R>::name << ' ' << name << ": coupling of two copies, real "
              << brief<R>(x) << " skew " << brief<R>(y) << " modulus " << brief<R>(size) << '\n';
    check(size > R(1) / R(1000), name + ": the copies are not coupled");
    for (Index mu = 0; mu < c.rows(); ++mu) {
        const R p = c(mu, copies[1]), q = c(mu, copies[1] + 1);
        c(mu, copies[1]) = (y * p - x * q) / size;
        c(mu, copies[1] + 1) = (x * p + y * q) / size;
    }
    // The rounding of these sums, far below the coupling in binary32 as well.
    R off(0);
    for (const auto& [f, factor] : {std::pair{&fock.alpha, 1}, {&fock.beta, 3}}) {
        for (const Index row : {0, 1}) {
            for (const Index column : {0, 1}) {
                const R wanted =
                    row == column ? R(0) : R(static_cast<int>(factor * (column - row))) * size;
                off = math::max(off, R(math::abs(R(coupling(*f, row, column) - wanted))));
            }
        }
    }
    std::cout << scalar_traits<R>::name << ' ' << name << ": after the turn off by "
              << brief<R>(off) << " limit " << brief<R>(R(R(256) * eps<R>())) << '\n';
    check(off <= R(256) * eps<R>(), name + ": the copies are not coupled as a pair");
}

// Characters 1 for A and 2 cos(2 pi k / 3) for the pair E: the average over the group is
// 0 for A A A E and 2 for A A E E.
template <RealScalar R>
void conjugate_pair(const std::string& name, const Molecular<R>& m, const ScfReference<R>& r,
                    Amplitudes<R>& t) {
    const std::size_t e = pair_species(name, m);
    // The first active orbital of a species.
    const auto find = [&](std::size_t s, std::size_t species, Index from) {
        const auto& x = r.orbitals[s];
        Index p = from;
        while (x.labels[static_cast<std::size_t>(x.active[static_cast<std::size_t>(p)])].species !=
               species) {
            ++p;
        }
        return p;
    };
    const Index i = find(0, 1 - e, 0), j = find(1, 1 - e, 0), oa = m.problem.n_alpha,
                ob = m.problem.n_beta, a = find(0, 1 - e, oa) - oa, x = find(0, e, oa) - oa,
                b = find(1, e, ob) - ob;
    const auto pair = t.pair(alpha, beta, i, j);
    const auto clean = check_forbidden(t, r, m.group()).value();
    const R size = clean.limit / R(2), one = pair(a, b), two = pair(x, b);
    pair(x, b) = R(two + size); // A A E E
    check(check_forbidden(t, r, m.group())->doubles == clean.doubles,
          name + ": A A E E is allowed");
    pair(a, b) = size; // A A A E
    check(near<R>(check_forbidden(t, r, m.group())->doubles, size, R(clean.limit / R(100))),
          name + ": A A A E is forbidden");
    pair(a, b) = R(3) * size;
    fails([&] { check_forbidden(t, r, m.group()); }, ErrorKind::numerical_failure,
          "CCSD norm of the forbidden doubles ");
    pair(a, b) = one;
    pair(x, b) = two;
}

// The same molecule with and without its group: orbital energies, energies and the
// forbidden amplitudes.
template <RealScalar R>
void with_group(const char* recipe_name, scf::Method method, const std::string& group,
                Formulation form = Formulation::spin_orbital) {
    const Recipe& r = recipe(recipe_name);
    const Molecular<R> off(r, Setup{method, 0});
    Molecular<R> on(r, Setup{method, 0, true});
    const std::string name = std::string(recipe_name) + (method == uhf ? ", UHF" : "");
    check(on.symmetric->group.name == group,
          name + ": group " + on.symmetric->group.name + ", expected " + group);
    if (group == "C3") {
        turn_pair(name, on); // before the references that are tested
    }
    for (const Index frozen : {0, 1}) {
        if (frozen == 0 && scalar_traits<R>::precision() > 113) {
            continue; // for the time of the test
        }
        const std::string all = name + ", core " + std::to_string(frozen);
        const auto x = off.make(form, frozen), y = on.make(form, frozen);
        same_levels<R>(all, x, y, first_order<R>());
        const auto s = solve_with_triples(x, off.group(), off.backend, tight<R>());
        auto t = solve_with_triples(y, on.group(), on.backend, tight<R>());
        same<R>(all + ", symmetry", s.ccsd, t.ccsd, first_order<R>());
        same_triples<R>(all + ", symmetry", s.triples, t.triples, first_order<R>());
        check(!s.forbidden, all + ": no group");
        check(t.forbidden.has_value(), all + ": forbidden amplitudes");
        forbidden_quality<R>(all, *t.forbidden);
        if (method == rohf) {
            step_quality(all, y);
        }
        if (group == "C3" && frozen == 0) {
            conjugate_pair(all, on, y, t.ccsd.amplitudes);
        }
    }
}

template <RealScalar R> void symmetry_on_and_off() {
    // For the time of the test the larger ones are left out in the wider types.
    with_group<R>("lih", rhf, "Cinfv", Formulation::closed_shell);
    if (scalar_traits<R>::precision() <= 113) {
        with_group<R>("beh", rohf, "Cinfv");
        with_group<R>("n", uhf, "O(3)");
    } else {
        with_group<R>("lih-triplet", rohf, "Cinfv");
    }
    if (scalar_traits<R>::precision() <= 53) {
        with_group<R>("fh", rhf, "Cinfv", Formulation::closed_shell);
        with_group<R>("fh", rhf, "Cinfv");
        with_group<R>("nh", rohf, "Cinfv");
        with_group<R>("nh", uhf, "Cinfv");
        with_group<R>("n-large", rohf, "O(3)");
        with_group<R>("ch3", rohf, "D3h");
        with_group<R>("lih6", rohf, "C3");
    }
}

// Another backend that counts what the triples ask for.
template <RealScalar R> class Counting final : public ContractionBackend<R> {
  public:
    using View = linalg::ConstMatrixView<R>;
    using Shapes = typename ContractionBackend<R>::Shapes;
    explicit Counting(const ContractionBackend<R>& inner)
        : ContractionBackend<R>(inner.basis_size()), inner_(inner) {}
    mutable Index blocks = 0, slices = 0;

  private:
    Index fock_elements() const override { return inner_.fock_workspace(); }
    void form_fock(View a, View b, linalg::MatrixView<R> fa, linalg::MatrixView<R> fb,
                   std::span<R> work) const override {
        inner_.fock(a, b, fa, fb, work);
    }
    Index block_elements(const Shapes& k) const override { return inner_.block_workspace(k); }
    void form_block(Spin s, Spin u, const std::array<Coefficient<R>, 4>& k, std::span<R> result,
                    std::span<R> work) const override {
        ++blocks;
        inner_.block(s, u, k[0], k[1], k[2], k[3], result, work);
    }
    Index ladder_elements(const LadderShape& s) const override {
        return inner_.pair_ladder_workspace(s);
    }
    void stream_ladder(const LadderRequest<R>& request,
                       const std::function<void(const PairProjection<R>&)>& consumer,
                       std::span<R> work) const override {
        inner_.pair_ladder(request, consumer, work);
    }
    Index slice_elements(Index b, Index d, Index c) const override {
        return inner_.hole_slice_workspace(b, d, c);
    }
    void form_slice(Spin s, Spin u, View b, View d, View c, View k, std::span<R> result,
                    std::span<R> work) const override {
        using enum IndexClass;
        ++slices;
        inner_.hole_slice(s, u, {b, particle}, {d, particle}, {c, particle}, {k, hole}, 0, result,
                          work);
    }
    const ContractionBackend<R>& inner_;
};

// CCSD(T) of a reference whose amplitudes break the symmetry of its labels: CCSD is
// solved, and the triples are not begun, though there are some.
template <RealScalar R>
void refused_before_the_triples(const Molecular<R>& m, const ScfReference<R>& r) {
    const Counting<R> backend(m.backend);
    fails([&] { solve_with_triples(r, m.group(), backend, SolverOptions<R>{}); },
          ErrorKind::numerical_failure, "CCSD norm of the forbidden ");
    check(backend.blocks > 0 && backend.slices == 0,
          "forbidden amplitudes: " + std::to_string(backend.slices) + " slices after " +
              std::to_string(backend.blocks) + " blocks");
    check(cc::detail::triples_plan(r.space, m.backend.basis_size()) > 0,
          "forbidden amplitudes: there is no triple");
}

// Amplitudes that do not have the symmetry of the labels.
template <RealScalar R> void forbidden_refusals() {
    const Molecular<R> m(recipe("fh"), Setup{rhf, 1, true});
    for (const auto form : {Formulation::closed_shell, Formulation::spin_orbital}) {
        auto r = m.make(form, 1);
        auto s = solve(r.space, m.backend, SolverOptions<R>{});
        const R limit = check_forbidden(s.amplitudes, r, m.group())->limit;
        const auto [o, v] = r.space.spins[0].counts();
        const auto species = [&](Index active) {
            const auto& x = r.orbitals[0];
            return x.labels[static_cast<std::size_t>(x.active[static_cast<std::size_t>(active)])]
                .species;
        };
        // The smallest orbitals i and a of different species.
        Index i = 0, a = 0;
        while (a < v && species(i) == species(o + a)) {
            ++a;
        }
        check(a < v, "fh: no forbidden single");
        for (const bool above : {false, true}) {
            // Both spins count in the norm: x sqrt(2).
            const R x = limit * (above ? R(3) : R(2)) / R(4);
            auto& t = s.amplitudes;
            const R kept = t.singles(alpha)(a, i);
            t.singles(alpha)(a, i) = t.singles(beta)(a, i) = x;
            if (above) {
                fails([&] { check_forbidden(t, r, m.group()); }, ErrorKind::numerical_failure,
                      "CCSD norm of the forbidden singles ");
            } else {
                check(near<R>(check_forbidden(t, r, m.group())->singles, R(x * math::sqrt(R(2))),
                              R(limit / R(100))),
                      "weight of a forbidden single");
            }
            t.singles(alpha)(a, i) = t.singles(beta)(a, i) = kept;
        }
        // A pair of one orbital i and two virtuals of different species. A species of
        // dimension one is its own partner, so that no invariant exists.
        Index single = 0, other = 0;
        const auto dimension = [&](Index active) {
            return m.symmetric->adapted.blocks[species(active)].dimension;
        };
        while (single < o && dimension(single) != 1) {
            ++single;
        }
        while (other < v && species(o) == species(o + other)) {
            ++other;
        }
        check(single < o && other < v, "fh: no forbidden double");
        auto& t = s.amplitudes;
        const auto pair = t.pair(alpha, beta, single, single);
        for (const bool above : {false, true}) {
            const R x = limit * (above ? R(3) : R(2)) / R(4);
            const R kept = pair(0, other), exchanged = pair(other, 0);
            pair(0, other) = pair(other, 0) = x;
            if (above) {
                fails([&] { check_forbidden(t, r, m.group()); }, ErrorKind::numerical_failure,
                      "CCSD norm of the forbidden doubles ");
                // With both the singles are named.
                const R clean = t.singles(alpha)(a, i);
                t.singles(alpha)(a, i) = t.singles(beta)(a, i) = x;
                fails([&] { check_forbidden(t, r, m.group()); }, ErrorKind::numerical_failure,
                      "CCSD norm of the forbidden singles ");
                t.singles(alpha)(a, i) = t.singles(beta)(a, i) = clean;
            } else {
                check(near<R>(check_forbidden(t, r, m.group())->doubles, R(x * math::sqrt(R(2))),
                              R(limit / R(100))),
                      "weight of a forbidden double");
            }
            pair(0, other) = kept;
            pair(other, 0) = exchanged;
        }
        // Equal spins, one element with its antisymmetric partners: it counts once.
        // Three functions without angular momentum along the axis and one with +-1:
        // the integral over the rotations vanishes.
        if (form == Formulation::spin_orbital) {
            const auto momentum = [&](Index active) {
                return std::get<symmetry::AxialSpecies>(
                           m.symmetric->adapted.blocks[species(active)].descriptor)
                    .frequency;
            };
            const auto next = [&](Index from, Index to, Index wanted) {
                while (from < to && momentum(from) != wanted) {
                    ++from;
                }
                check(from < to, "fh: no orbital for a forbidden double of equal spins");
                return from;
            };
            const Index h = next(0, o, 0), k = next(h + 1, o, 0);
            Index c = next(o, o + v, 0) - o, d = next(o, o + v, 1) - o;
            if (c > d) {
                std::swap(c, d);
            }
            for (const Spin spin : {alpha, beta}) {
                const auto hk = t.pair(spin, spin, h, k), kh = t.pair(spin, spin, k, h);
                const R kept = hk(c, d);
                const auto put = [&](const R& x) {
                    hk(c, d) = kh(d, c) = x;
                    hk(d, c) = kh(c, d) = R(-x);
                };
                put(R(limit / R(2)));
                check(near<R>(check_forbidden(t, r, m.group())->doubles, R(limit / R(2)),
                              R(limit / R(100))),
                      "weight of a forbidden double of equal spins");
                put(R(limit * R(3) / R(2)));
                fails([&] { check_forbidden(t, r, m.group()); }, ErrorKind::numerical_failure,
                      "CCSD norm of the forbidden doubles ");
                put(kept);
            }
        }
        // The limit grows with the amplitudes.
        for (Index p = 0; p < o; ++p) {
            if (species(p) == species(o)) {
                const R clean = t.singles(alpha)(0, p);
                t.singles(alpha)(0, p) = t.singles(beta)(0, p) = R(64);
                check(check_forbidden(t, r, m.group())->limit > R(64) * rough<R>(),
                      "limit of large amplitudes");
                t.singles(alpha)(0, p) = t.singles(beta)(0, p) = clean;
                break;
            }
            check(p + 1 < o, "fh: no allowed single");
        }
        // Two virtual orbitals of different species mixed by the angle of (7, 24, 25)
        // in every array of the space: a good solution in orbitals that break the
        // symmetry of the labels.
        Index b = 0;
        while (b < v && species(o) == species(o + b)) {
            ++b;
        }
        check(b < v, "fh: one virtual species");
        for (std::size_t k = 0; k < (r.space.closed_shell ? 1U : 2U); ++k) {
            auto& spin = r.space.spins[k];
            const auto turn = [](R& x, R& y) {
                const R p = x, q = y;
                x = (R(24) * p + R(7) * q) / R(25);
                y = (R(24) * q - R(7) * p) / R(25);
            };
            for (Index mu = 0; mu < spin.virtuals.rows(); ++mu) {
                turn(spin.virtuals(mu, 0), spin.virtuals(mu, b));
            }
            for (Index p = 0; p < o + v; ++p) {
                turn(spin.fock(p, o), spin.fock(p, o + b));
            }
            for (Index p = 0; p < o + v; ++p) {
                turn(spin.fock(o, p), spin.fock(o + b, p));
            }
        }
        const auto broken = solve(r.space, m.backend, SolverOptions<R>{});
        check(near<R>(broken.total_energy, s.total_energy, R(R(16) * SolverOptions<R>{}.residual)),
              "fh: a rotation inside the virtual space");
        fails([&] { check_forbidden(broken.amplitudes, r, m.group()); },
              ErrorKind::numerical_failure, "CCSD norm of the forbidden ");
        refused_before_the_triples(m, r);
        fails([&] { check_forbidden(s.amplitudes, r, {&m.symmetric->adapted, nullptr}); },
              ErrorKind::internal_error, "inconsistent");
    }
    // Labels of beta alone that do not belong to its amplitudes.
    const Molecular<R> open(recipe("nh"), Setup{rohf, 1, true});
    auto r = open.make(Formulation::spin_orbital, 1);
    const auto s = solve(r.space, open.backend, SolverOptions<R>{});
    check_forbidden(s.amplitudes, r, open.group());
    auto& labels = r.orbitals[1].labels;
    const auto o = static_cast<std::size_t>(open.problem.n_beta);
    std::rotate(labels.begin() + static_cast<std::ptrdiff_t>(o),
                std::ranges::find_if(labels.begin() + static_cast<std::ptrdiff_t>(o), labels.end(),
                                     [&](const auto& x) { return x.species != labels[o].species; }),
                labels.end());
    fails([&] { check_forbidden(s.amplitudes, r, open.group()); }, ErrorKind::numerical_failure,
          "CCSD norm of the forbidden ");
    refused_before_the_triples(open, r);
}

// An adaptation with 4095 species of a line, frequencies 0 to 4094 in this order, of
// which the orbitals use 0, 2047 and 4094: s, p and d. Four of them have an invariant
// if a sum of the frequencies with signs is zero. 4095^4 bytes exceed an address space
// of 47 bits, so that memory for every quartet of species cannot be had.
template <RealScalar R> void many_species() {
    constexpr std::size_t s = 0, p = 2047, d = 4094;
    using Labels = std::vector<std::size_t>;
    symmetry::SpeciesSet<R> catalogue;
    symmetry::Adaptation<R> adapted;
    for (Index k = 0; k <= Index(d); ++k) {
        adapted.blocks.push_back(
            {"", k == 0 ? 1 : 2, 0, 0, false,
             symmetry::AxialSpecies{k, {}, k == 0 ? std::optional<int>(1) : std::nullopt}});
    }
    const WorkingGroup<R> group{&adapted, &catalogue};
    const auto label = [](ScfReference<R>& r, const Labels& a, const Labels& b) {
        for (const auto& [spin, species] : {std::pair{0U, &a}, std::pair{1U, &b}}) {
            r.orbitals[spin].labels.clear();
            for (const std::size_t x : *species) {
                r.orbitals[spin].labels.push_back({x, 0, 0});
            }
        }
    };
    const auto amplitudes = [](const ScfReference<R>& r) {
        return r.space.closed_shell
                   ? Amplitudes<R>(r.space.spins[0].counts())
                   : Amplitudes<R>(r.space.spins[0].counts(), r.space.spins[1].counts());
    };
    const R e = eps<R>();
    const auto expect = [&](const Amplitudes<R>& t, const ScfReference<R>& r, int singles,
                            int doubles, const R& all, const std::string& what) {
        const auto f = check_forbidden(t, r, group).value();
        check(near<R>(f.singles, R(R(singles) * e), R(R(64) * e * e)) &&
                  near<R>(f.doubles, R(R(doubles) * e), R(R(64) * e * e)),
              what + ": forbidden singles and doubles in e: " + brief(R(f.singles / e)) + ", " +
                  brief(R(f.doubles / e)));
        check(near<R>(f.limit, R(rough<R>() * all), R(R(16) * e * rough<R>())), what + ": limit");
    };
    // Forbidden amplitudes are multiples of e. The allowed ones are 1, far above the
    // limit, so that one that is taken for forbidden is refused.
    {
        const Handmade<R> m(8, 3, 2, uhf);
        auto r = m.make();
        label(r, {s, p, p, p, p, d, d, s}, {d, d, s, p, p, s, p, p});
        auto t = amplitudes(r);
        const auto equal = [&](Spin u, Index i, Index j, Index a, Index b, const R& x) {
            const auto ij = t.pair(u, u, i, j), ji = t.pair(u, u, j, i);
            ij(a, b) = ji(b, a) = x;
            ij(b, a) = ji(a, b) = R(-x);
        };
        t.singles(alpha)(0, 0) = R(3) * e;           // s to p
        t.singles(beta)(1, 0) = R(4) * e;            // d to p
        t.singles(alpha)(1, 2) = R(1);               // p to p
        equal(alpha, 0, 1, 2, 4, e);                 // s p, d s
        equal(alpha, 1, 2, 0, 4, R(2) * e);          // p p, p s
        equal(alpha, 0, 1, 1, 2, R(1));              // s p, p d
        equal(beta, 0, 1, 0, 1, R(4) * e);           // d d, s p
        equal(beta, 0, 1, 1, 2, R(1));               // d d, p p
        t.pair(alpha, beta, 0, 0)(4, 1) = R(10) * e; // s d, s p
        t.pair(alpha, beta, 0, 0)(2, 0) = R(1);      // s d, d s
        expect(t, r, 5, 11, R(2), "many species, spin blocks");
    }
    {
        const Handmade<R> m(8, 3, 3, rhf);
        auto r = m.make(Formulation::closed_shell);
        const Labels labels{s, p, p, p, p, d, d, s};
        label(r, labels, labels);
        auto t = amplitudes(r);
        // With its exchange, and without that of the particles alone: weight 4.
        const auto put = [&](Index i, Index j, Index a, Index b, const R& x) {
            t.pair(alpha, beta, i, j)(a, b) = t.pair(alpha, beta, j, i)(b, a) = x;
        };
        t.singles(alpha)(0, 0) = t.singles(alpha)(1, 0) = R(3) * e; // s to p; weight 2
        t.singles(alpha)(2, 1) = t.singles(alpha)(3, 2) = R(4) * e; // p to d
        put(0, 1, 2, 4, e);                                         // s p, d s
        put(1, 2, 0, 4, R(2) * e);                                  // p p, p s
        put(0, 2, 4, 3, R(4) * e);                                  // s p, s d
        put(1, 2, 2, 1, R(10) * e);                                 // p p, d p
        put(0, 1, 1, 2, R(1));                                      // s p, p d
        expect(t, r, 10, 22, R(2), "many species, closed shell");
    }
    // Every status, that of the arguments also where no double asks for a rank.
    const auto refused = [&](const ScfReference<R>& r, ErrorKind kind, const char* message) {
        fails([&] { check_forbidden(amplitudes(r), r, group); }, kind, message);
    };
    auto pair = Handmade<R>(2, 1, 1, rhf).make(Formulation::closed_shell);
    label(pair, {d, d}, {d, d});
    check_forbidden(amplitudes(pair), pair, group);
    adapted.blocks[d].dimension = 1;
    refused(pair, ErrorKind::internal_error, "inconsistent");
    adapted.blocks[d].dimension = 2;
    // A sum: that of the frequencies.
    adapted.blocks[d].descriptor =
        symmetry::AxialSpecies{std::numeric_limits<Index>::max(), {}, {}};
    refused(pair, ErrorKind::unsupported, "CCSD invariant rank out of range");
    // A product: 2 l + 1 of an atom.
    adapted.blocks[d].descriptor = symmetry::AtomicSpecies{std::numeric_limits<Index>::max(), -1};
    refused(pair, ErrorKind::unsupported, "CCSD invariant rank out of range");

    auto single = Handmade<R>(2, 1, 0, uhf).make();
    label(single, {s, s}, {s, s});
    check_forbidden(amplitudes(single), single, group);
    catalogue.species.push_back({"", 1, {}}); // a line has no catalogue
    refused(single, ErrorKind::internal_error, "inconsistent");
    adapted.class_sizes = {std::numeric_limits<Index>::max(), 1};
    refused(single, ErrorKind::unsupported, "CCSD invariant rank out of range");

    // One species of a finite group, whose character is infinite.
    adapted.class_sizes = {1};
    adapted.blocks = {{"", 1, 1, 0, false, symmetry::FiniteSpecies{0}}};
    catalogue.species = {{"", 1, {{"", 1, {{R(1)}}, {}}}}};
    label(pair, {s, s}, {s, s});
    check_forbidden(amplitudes(pair), pair, group);
    // The order of the group times e is 1, so that no precision is left, and 2^-6, so
    // that the allowance is about 1/2, not below 1/4. In the wider types no Index is
    // large enough.
    if (scalar_traits<R>::precision() < std::numeric_limits<Index>::digits) {
        for (const int bits : {1, 7}) {
            adapted.class_sizes = {Index(1) << (scalar_traits<R>::precision() - bits)};
            refused(pair, ErrorKind::numerical_failure, "CCSD invariant rank is not resolved");
        }
        adapted.class_sizes = {1};
    }
    catalogue.species[0].members[0].characters[0].real =
        math::adjacent(scalar_traits<R>::largest(), true);
    refused(pair, ErrorKind::numerical_failure, "CCSD invariant rank is not resolved");
}

// CH2, Watts, Gauss and Bartlett (1993), table I, with the data of Bauschlicher and
// Taylor (1986), tables I and II (bibliography.md, watts-1993 and
// bauschlicher-taylor-1986): carbon 1s frozen, to half a unit of the last digit. The
// energies of the singlet are printed with the integer part -38; see
// docs/verification/cc.md, "Published CH2".
template <RealScalar R> void methylene(bool singlet_only) {
    const auto molecule = [](const char* x, const char* z, const char* d, Index a, Index b) {
        Recipe r{
            "ch2",
            {{"C", {"0", "0", "0"}}, {"H", {x, "0", z}}, {"H", {std::string("-") + x, "0", z}}},
            {},
            0,
            a,
            b,
            rhf,
            1};
        const auto add = [&r](std::int64_t atom, int l, std::vector<std::string> exponents,
                              std::vector<std::string> coefficients) {
            r.contracted.push_back(
                {atom, l, std::move(exponents), std::move(coefficients), "basis"});
        };
        add(0, 0, {"4232.61", "634.882", "146.097", "42.4974", "14.1892", "1.9666"},
            {"0.002029", "0.015535", "0.075411", "0.257121", "0.596555", "0.242517"});
        for (const char* s : {"5.1477", "0.4962", "0.1533"}) {
            add(0, 0, {s}, {"1"});
        }
        add(0, 1, {"18.1557", "3.9864", "1.1429", "0.3594"},
            {"0.018534", "0.115442", "0.386206", "0.640089"});
        add(0, 1, {"0.1146"}, {"1"});
        add(0, 2, {d}, {"1"});
        for (const std::int64_t h : {1, 2}) {
            add(h, 0, {"19.2406", "2.8992", "0.6534"}, {"0.032828", "0.231208", "0.817238"});
            add(h, 0, {"0.1776"}, {"1"});
            add(h, 1, {"1.0"}, {"1"});
        }
        return r;
    };
    const Recipe triplet = molecule("1.871093", "0.82525", "0.74", 5, 3),
                 singlet = molecule("1.644403", "1.32213", "0.51", 4, 4);
    const R half = parse_decimal<R>("0.501e-6");
    const auto published = [&](const Recipe& r, scf::Method method, const char* scf,
                               const char* printed, const char* printed_triples) {
        const R ccsd = parse_decimal<R>(printed), corrected = parse_decimal<R>(printed_triples);
        const Molecular<R> m(r, Setup{method, 1});
        check(m.space().spins[0].fock.rows() == 25, "ch2: 26 functions");
        const auto [s, forbidden, e, memory] =
            solve_with_triples(m.reference, m.group(), m.backend, SolverOptions<R>{});
        std::cout << std::setprecision(12) << "ch2 SCF " << m.result.total << " CCSD "
                  << s.total_energy << " published " << ccsd << " difference "
                  << s.total_energy - ccsd << " evaluations " << s.history.size() << '\n';
        check(scf == nullptr || math::abs(m.result.total - parse_decimal<R>(scf)) <= half,
              "ch2: published SCF");
        check(math::abs(s.total_energy - ccsd) <= half, "ch2: published CCSD");
        std::cout << "ch2 CCSD(T) " << e.total_energy << " published " << corrected
                  << " difference " << e.total_energy - corrected << " singles " << e.singles
                  << " Fock " << e.fock << '\n';
        check(math::abs(e.total_energy - corrected) <= half, "ch2: published CCSD(T)");
        if (method == rohf) {
            step_quality("ch2", m.reference);
            check(math::abs(e.fock) > R(8) * half, "ch2: the Fock term counts");
        }
        if (method == rhf) {
            const auto one = m.make(Formulation::closed_shell, 1);
            const auto closed = solve_with_triples(one, m.group(), m.backend, SolverOptions<R>{});
            check(math::abs(closed.ccsd.total_energy - ccsd) <= half,
                  "ch2: published CCSD, closed shell");
            check(math::abs(closed.triples.total_energy - corrected) <= half,
                  "ch2: published CCSD(T), closed shell");
        }
    };
    if (singlet_only) {
        published(singlet, rhf, "-38.886297", "-39.023639", "-39.026310");
    } else {
        published(triplet, uhf, nullptr, "-39.044170", "-39.045900");
        published(triplet, rohf, "-38.927947", "-39.044087", "-39.045856");
    }
}

template <RealScalar R> void models() {
    stationarity<R>();
    step<R>();
    reduction_scale<R>();
    gaps_and_cuts<R>();
    forbidden_arguments<R>();
}
template <RealScalar R> void molecules() {
    rotated_classes<R>("beh");
    rotated_classes<R>("lih-triplet");
    special_cases<R>();
    if (scalar_traits<R>::precision() <= 53) {
        forbidden_refusals<R>();
    }
}
template <RealScalar R> void all() {
    models<R>();
    molecules<R>();
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string_view mode = argc > 1 ? argv[1] : "";
        if (mode == "types") {
            all<Binary32>();
            all<Binary64>();
        } else if (mode == "symmetry") {
            symmetry_on_and_off<Binary32>();
            symmetry_on_and_off<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (mode == "binary128") {
            all<Binary128>();
            symmetry_on_and_off<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (mode == "mpfr") { // in four parts, for the time of each
            special_cases<MultiPrecision>();
        } else if (mode == "mpfr-symmetry") {
            symmetry_on_and_off<MultiPrecision>();
        } else if (mode == "mpfr-classes") {
            models<MultiPrecision>();
            rotated_classes<MultiPrecision>("beh");
        } else if (mode == "mpfr-classes-lih") {
            rotated_classes<MultiPrecision>("lih-triplet");
#endif
        } else if (mode == "species") {
            many_species<Binary32>();
            many_species<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            many_species<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
            many_species<MultiPrecision>();
#endif
        } else if (mode == "ch2") {
            methylene<Binary64>(false);
        } else if (mode == "ch2-singlet") {
            methylene<Binary64>(true);
        } else {
            check(false, "usage: test_cc_reference types|symmetry|binary128|mpfr|mpfr-symmetry|"
                         "mpfr-classes|mpfr-classes-lih|species|ch2|ch2-singlet");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

// The ROHF second-order energy of posthf::mp2 beside the coupled-cluster reference and
// solver: docs/verification/mp2.md, "Step 2: independent references", 2 and 3, and the
// comparisons between two calculations of one molecule. The test is here because posthf
// does not know cc.
#include "handmade.hpp"
#include "molecule.hpp"

#include "mahoqc/posthf/mp2.hpp"

#include <sstream>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using posthf::Mp2Reference, posthf::Mp2Result;
using enum scf::Method;

template <RealScalar R> R eps() { return scalar_traits<R>::epsilon(); }

template <RealScalar R> Mp2Result<R> second_order(const Molecular<R>& m, Index frozen) {
    const auto group = m.group();
    return posthf::mp2<R>({m.problem, m.result, m.options, group.adapted, group.catalogue},
                          {.frozen_core = frozen});
}

// Everything that both programs measure of the reference, bit for bit.
template <RealScalar R>
void same_reference(const std::string& name, const Mp2Result<R>& a, const ScfReference<R>& b) {
    const auto& x = a.open_shell.value();
    const auto& y = b.checks;
    check(a.energy_change == y.energy_change_limit &&
              a.orbital_gradient == y.orbital_gradient_limit && a.metric == y.metric_limit &&
              x.metric == y.metric && x.stationarity == y.stationarity &&
              x.stationarity_sum == *y.stationarity_sum &&
              x.stationarity_scale == y.stationarity_scale &&
              x.stationarity_limit == y.stationarity_limit &&
              x.semicanonical_metric == y.semicanonical->metric && x.reduction == y.defect &&
              x.reduction_limit == y.semicanonical->reduction_limit && x.scale == y.scale &&
              a.canonical_defect == math::max(y.defect[0], y.defect[1]) &&
              a.resolution == y.resolution && a.gap == b.space.gap_limit &&
              x.fock_coupling == y.fock_coupling,
          name + ": a measured value differs from that of cc");
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& spin = s == 0 ? a.alpha : a.beta;
        const auto& orbitals = b.orbitals[s];
        const auto counts = b.space.spins[s].counts();
        check(spin.frozen == orbitals.frozen && spin.gap == y.gap[s] &&
                  spin.freeze_gap == y.freeze_gap[s] && spin.active_occupied == counts.occupied &&
                  spin.active_virtual == counts.virtuals,
              name + ": the core differs from that of cc");
        for (Index p = 0; p < orbitals.energies.size(); ++p) {
            check(x.energies[s](p) == orbitals.energies(p), name + ": levels differ from cc");
        }
    }
}

// Hand-made records ------------------------------------------------------------

// The check that refused a record, and the numbers in its text.
struct Outcome {
    std::string stage;
    std::vector<std::string> numbers;
    bool operator==(const Outcome&) const = default;
};
Outcome outcome(const std::string& text) {
    // Text of cc, text of mp2. The first line that fits counts. An element of f that is not
    // finite has one text in cc, also where the reduction is measured.
    static const std::vector<std::pair<std::string, std::string>> stages{
        {"nonfinite Fock matrix", "nonfinite Fock matrix"},
        {"nonfinite alpha Fock matrix", "nonfinite alpha Fock matrix"},
        {"nonfinite beta Fock matrix", "nonfinite beta Fock matrix"},
        {"nonfinite limit of the gaps", "nonfinite gap gate"},
        {"nonfinite alpha metric defect after", "nonfinite alpha semicanonical metric defect"},
        {"nonfinite beta metric defect after", "nonfinite beta semicanonical metric defect"},
        {"nonfinite alpha metric defect", "nonfinite MO defect"},
        {"nonfinite alpha metric defect", "nonfinite defect norm"},
        {"nonfinite limit of the alpha semi", "nonfinite limit of the alpha semi"},
        {"nonfinite limit of the beta semi", "nonfinite limit of the beta semi"},
        {"nonfinite alpha semi", "nonfinite alpha semi"},
        {"nonfinite beta semi", "nonfinite beta semi"},
        {"nonfinite alpha open-virtual", "nonfinite alpha open-virtual"},
        {"nonfinite beta closed-open", "nonfinite beta closed-open"},
        {"nonfinite sum of the alpha", "nonfinite sum of the alpha"},
        {"Fock build: nonfinite", "Fock build: nonfinite"},
        {"SCF energy change", "achieved energy change="},
        {"SCF orbital gradient", "achieved orbital gradient="},
        {"alpha metric defect after", "alpha semicanonical metric defect="},
        {"beta metric defect after", "beta semicanonical metric defect="},
        {"alpha metric defect", "alpha metric="},
        {"alpha open-virtual Fock block", "alpha open-virtual Fock block="},
        {"beta closed-open Fock block", "beta closed-open Fock block="},
        {"sum of the alpha and beta", "sum of the alpha and beta"},
        {"alpha semicanonical reduction defect", "alpha semicanonical reduction defect="},
        {"beta semicanonical reduction defect", "beta semicanonical reduction defect="},
        {"alpha gap", "alpha reference gap="},
        {"beta gap", "beta reference gap="},
        {"alpha frozen core of 1 splits", "alpha frozen boundary 1 splits"},
        {"alpha frozen core of 1: gap", "alpha frozen boundary 1 gap="},
        {"beta frozen core of 1 splits", "beta frozen boundary 1 splits"},
        {"beta frozen core of 1: gap", "beta frozen boundary 1 gap="}};
    Outcome found;
    for (const auto& [cc_text, mp2_text] : stages) {
        if (text.find(cc_text) != std::string::npos || text.find(mp2_text) != std::string::npos) {
            found.stage = cc_text;
            break;
        }
    }
    if (found.stage.empty() && text.starts_with("SCF ")) { // both programs call the same step
        found.stage = "step of scf: " + text;
    }
    check(!found.stage.empty(), "an unexpected refusal: " + text);
    std::string words = text;
    std::ranges::replace(words, '=', ' ');
    std::istringstream stream(words);
    for (std::string word; stream >> word;) {
        if (word.find_first_of("0123456789") != std::string::npos && word.find('e') < word.size()) {
            found.numbers.push_back(word);
        }
    }
    return found;
}

// What only mp2 tests, after the checks that both have: the slices, the arithmetic of the
// energy and the norm of f_ia.
bool only_mp2(const std::string& text) {
    for (const char* part :
         {"slice reconstruction", "off-species leakage", "(i,a", "range failure",
          "occupied-virtual Fock block", "nonfinite energy", "nonfinite denominator gate",
          "nonfinite singles", "nonfinite same spin", "nonfinite correlation", "nonfinite total"}) {
        if (text.find(part) != std::string::npos) {
            return true;
        }
    }
    return false;
}

// Records with up to three faults of any size. Both programs accept the same ones with the
// same numbers and refuse the others at the same check: its order is that of cc. With `huge`
// there are up to five, near the largest number of the type, so that sums and norms overflow.
template <RealScalar R> void records(bool huge) {
    std::uint32_t seed = huge ? 12272026 : 20261227;
    const auto draw = [&seed](std::uint32_t below) -> std::uint32_t {
        seed = static_cast<std::uint32_t>(std::uint64_t{seed} * 48271 % 2147483647);
        return seed / 16 % below;
    };
    const auto orbital = [&](Index n) { return Index{draw(static_cast<std::uint32_t>(n))}; };
    std::map<std::string, int> seen;
    const R top = scalar_traits<R>::largest();
    const std::array<R, 5> size =
        huge ? std::array<R, 5>{R(top / R(4) * R(3)), R(top / R(8) * R(5)), R(top / R(2)),
                                math::sqrt(top), R(R(1) / R(4))}
             : std::array<R, 5>{R(R(8) * eps<R>()), R(R(512) * eps<R>()),
                                R(R(4) * math::sqrt(eps<R>())), R(R(64) * math::sqrt(eps<R>())),
                                R(R(1) / R(4))};
    const int count = (scalar_traits<R>::precision() > 53 ? 300 : 3000) / (huge ? 3 : 1);
    for (int i = 0; i < count; ++i) {
        const Index closed = orbital(3) + 1, open = orbital(3), n = closed + open + 1 + orbital(2);
        Handmade<R> m(n, closed + open, closed, rohf);
        scf::Blocking<R> blocking;
        const bool labelled = draw(2) == 1;
        if (labelled) {
            // One copy of one row each, or a copy of two rows among the closed ones.
            std::vector<Index> dimensions(static_cast<std::size_t>(n), 1);
            if (closed > 1 && draw(2) == 1) {
                dimensions.pop_back();
                dimensions[0] = 2;
                m.h(1, 1) = m.h(0, 0);
            }
            m.label(dimensions);
            m.adapted.frame = m.unit.clone();
            m.adapted.retained = m.unit.clone();
            m.adapted.coefficients = m.unit.clone();
            m.adapted.checks.emplace_back(m.unit.clone(), 1);
            for (auto& block : m.adapted.blocks) {
                block.descriptor = symmetry::AxialSpecies{block.dimension - 1, {}, {}};
                if (block.dimension == 1) {
                    block.descriptor = symmetry::AxialSpecies{0, {}, 1};
                }
            }
            m.options.prepare = [&](auto&) -> const scf::Blocking<R>& { return blocking; };
        }
        if (draw(4) == 0) {
            m.result.overlap_eigenvalues(0) = R(1) / R(65536);
        }
        for (std::uint32_t faults = draw(huge ? 6 : 4); faults > 0; --faults) {
            const R x = size[draw(5)] * (draw(2) == 1 ? R(1) : R(-1));
            const Index p = orbital(n), q = orbital(n);
            switch (draw(8)) {
            case 0:
            case 1:
                if (p != q) {
                    m.couple(p, q, x);
                }
                break;
            case 2:
            case 3:
                m.exchange(p, q, orbital(closed + open), x);
                break;
            case 4:
                if (const R e = m.h(q, q) + x; math::is_finite(e)) {
                    m.level(p, e);
                }
                break;
            case 5:
                m.overlap(p, q) += x;
                m.overlap(q, p) = m.overlap(p, q);
                break;
            case 6:
                m.result.history.back().energy_change = x;
                break;
            default:
                m.result.history.back().max_residual = math::abs(x);
            }
        }
        const Index frozen = draw(2);
        std::optional<ScfReference<R>> reference;
        std::string cc_text, mp2_text;
        try {
            reference = m.make(Formulation::spin_orbital, frozen);
        } catch (const Error& e) {
            cc_text = e.what();
        }
        const auto problem = m.problem();
        try {
            const auto r =
                posthf::mp2<R>({problem, m.result, m.options, labelled ? &m.adapted : nullptr,
                                labelled ? &m.catalogue : nullptr},
                               {.frozen_core = frozen});
            check(reference.has_value(), "refused by cc only: " + cc_text);
            same_reference<R>("record " + std::to_string(i), r, *reference);
            ++seen["accepted"];
            continue;
        } catch (const Error& e) {
            mp2_text = e.what();
        }
        if (reference && only_mp2(mp2_text)) {
            ++seen["refused by mp2 after these checks"];
            continue;
        }
        check(!reference, "refused by mp2 only: " + mp2_text);
        const Outcome a = outcome(cc_text), b = outcome(mp2_text);
        check(a == b, "different refusals: " + cc_text + "; " + mp2_text);
        ++seen[a.stage];
    }
    std::cout << scalar_traits<R>::name << (huge ? " huge" : "") << " records:";
    for (const auto& [stage, times] : seen) {
        std::cout << ' ' << stage << ' ' << times << ';';
    }
    std::cout << '\n';
    check(count < 1000 || seen.size() >= 14, "too few kinds of refusal");
}

// Two faults with numbers near the largest one of the type, in the order of cc.
template <RealScalar R> void overflow() {
    const R top = scalar_traits<R>::largest(), large = top / R(4) * R(3);
    const auto refusals = [](const Handmade<R>& m, Index frozen) -> std::array<std::string, 2> {
        std::array<std::string, 2> text;
        try {
            (void)m.make(Formulation::spin_orbital, frozen);
        } catch (const Error& e) {
            text[0] = e.what();
        }
        const auto problem = m.problem();
        try {
            (void)posthf::mp2<R>({problem, m.result, m.options}, {.frozen_core = frozen});
        } catch (const Error& e) {
            text[1] = e.what();
        }
        return text;
    };
    const auto both = [&](const Handmade<R>& m, Index frozen, const std::string& wanted) {
        const auto [a, b] = refusals(m, frozen);
        check(a.find(wanted) != std::string::npos && b.find(wanted) != std::string::npos,
              "wanted: " + wanted + "; cc: " + a + "; mp2: " + b);
    };
    // The sum of f_cv of both spins overflows, and f_ov of alpha is above its limit: every
    // element comes before the first norm.
    Handmade<R> sum(3, 2, 1, rohf);
    sum.couple(1, 2, R(1));
    sum.couple(0, 2, large);
    both(sum, 0, "nonfinite Fock matrix");
    sum.couple(0, 2, R(0));
    both(sum, 0, "alpha open-virtual Fock block");
    // The scale of the reduction limit: NaN with both large levels in one class, infinite with
    // one in each.
    for (const Index alpha : {2, 1}) {
        Handmade<R> scale(2, alpha, 0, rohf);
        scale.level(0, -large);
        scale.level(1, large);
        both(scale, 0, "nonfinite limit of the alpha semicanonical reduction defect");
    }
    both(coupled_levels<R>(large), 0, // NaN, with a defect above the limit of 1
         "nonfinite limit of the alpha semicanonical reduction defect");
    // f_ia = -x for alpha and x for beta, so that the sum of both spins is zero.
    const auto opposite = [](Handmade<R>& m, Index i, Index a, Index open, const R& x) {
        m.couple(i, a, x);
        m.exchange(i, a, open, R(R(2) * x));
    };
    // Two nearly dependent functions 2 and 3 with the closed orbitals 4 (1, 1) and (1, -1) / 4
    // of the levels 1 and 2, and an operator between them and the virtual ones for which f_ia
    // of the first is zero as a difference of two products. The step mixes five virtual
    // orbitals evenly; then the products overflow in this element of f alone. Beside it a cut
    // between two equal levels.
    Handmade<R> step(10, 5, 4, rohf);
    step.level(1, R(0));
    for (Index p = 5; p < 10; ++p) {
        step.level(p, R(9));
        for (Index q = 5; q < p; ++q) {
            step.couple(p, q, -R(1));
        }
    }
    const R small = R(1) / R(64);
    auto& density = step.result.restricted_open.value();
    for (const auto& [p, q] : {std::pair{2, 2}, {2, 3}, {3, 2}, {3, 3}}) {
        const R sign = R(p == q ? 1 : -1);
        step.overlap(p, q) = small + sign * R(4);
        step.h(p, q) = small + sign * R(8);
        step.result.coefficients(p, q) = q == 2 ? R(4) : R(sign * R(-1) / R(4));
        density.density_alpha(p, q) = density.density_beta(p, q) = R(16) + sign / R(16);
        step.result.density(p, q) = R(32) + sign / R(8);
    }
    both(step, 1, "frozen");
    for (Index a = 5; a < 10; ++a) {
        opposite(step, 2, a, 4, R(top / R(5)));
        opposite(step, 3, a, 4, -R(top / R(5)));
    }
    both(step, 1, "nonfinite Fock matrix");
    // Only the norm of f_ia overflows, and its holes are frozen: cc has no such check, and mp2
    // refuses it after the core.
    Handmade<R> norm(7, 3, 2, rohf);
    for (Index a = 3; a < 7; ++a) {
        opposite(norm, 0, a, 2, R(top / R(20) * R(9)));
        opposite(norm, 1, a, 2, R(top / R(20) * R(a % 2 ? 9 : -9)));
    }
    const auto [a, b] = refusals(norm, 2);
    check(a.empty() && b == "MP2 nonfinite alpha occupied-virtual Fock block",
          "the norm of f_ia; cc: " + a + "; mp2: " + b);
}

// Molecules --------------------------------------------------------------------

// The sum X of MP2-EQ-119: 1/2 <ij||ab> t_i^a t_j^b over both spins with t = f_ia / D. The
// products of two singles are summed over the AO functions.
template <RealScalar R> R product_of_singles(const Molecular<R>& m, const ScfReference<R>& r) {
    const Index k = m.problem.overlap.rows();
    std::array<Matrix<R>, 2> d;
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& x = r.space.spins[s];
        const auto [o, v] = x.counts();
        d[s] = Matrix<R>(k, k); // sum of t C_mu,i C_nu,a
        for (Index i = 0; i < o; ++i) {
            for (Index a = 0; a < v; ++a) {
                const R t = x.fock(i, o + a) / (x.energies(i) - x.energies(o + a));
                for (Index nu = 0; nu < k; ++nu) {
                    for (Index mu = 0; mu < k; ++mu) {
                        d[s](mu, nu) += t * x.occupied(mu, i) * x.virtuals(nu, a);
                    }
                }
            }
        }
    }
    R sum(0);
    std::size_t at = 0;
    for (Index q = 0; q < k; ++q) {
        for (Index p = 0; p < k; ++p) {
            for (Index nu = 0; nu < k; ++nu) {
                for (Index mu = 0; mu < k; ++mu) {
                    const R w = m.problem.eri[at++]; // (mu nu|p q)
                    sum += w * (d[0](mu, nu) + d[1](mu, nu)) * (d[0](p, q) + d[1](p, q));
                    for (std::size_t s = 0; s < 2; ++s) {
                        sum -= w * d[s](mu, q) * d[s](p, nu);
                    }
                }
            }
        }
    }
    return sum / R(2);
}

// 64 K e A_x of docs/verification/mp2.md, "Budgets", for the terms of the second-order energy:
// what an error of 32 K e M in every f_ia and integral does to it, M the largest number.
template <RealScalar R> R rounding(const Molecular<R>& m, const ScfReference<R>& r) {
    const Index k = m.problem.overlap.rows();
    R largest = r.checks.scale;
    for (const R& x : m.problem.eri) {
        largest = math::max(largest, R(math::abs(x)));
    }
    const R unit = R(64) * math::from_integer<R>(k) * eps<R>();
    R sum(0); // A_x
    const auto add = [&](const R& x, const R& denominator) {
        sum += (math::abs(x) + unit * largest) * largest / math::abs(denominator);
    };
    // (i a|j b), i and a of spin s, j and b of spin u.
    const auto integral = [&](const SpinSpace<R>& s, Index i, Index a, const SpinSpace<R>& u,
                              Index j, Index b) -> R {
        R x(0);
        std::size_t at = 0;
        for (Index q = 0; q < k; ++q) {
            for (Index p = 0; p < k; ++p) {
                for (Index nu = 0; nu < k; ++nu) {
                    for (Index mu = 0; mu < k; ++mu) {
                        x += m.problem.eri[at++] * s.occupied(mu, i) * s.virtuals(nu, a) *
                             u.occupied(p, j) * u.virtuals(q, b);
                    }
                }
            }
        }
        return x;
    };
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& x = r.space.spins[s];
        const auto [o, v] = x.counts();
        const auto gap = [](const SpinSpace<R>& z, Index i, Index a) -> R {
            return z.energies(z.occupied.columns() + a) - z.energies(i);
        };
        for (Index i = 0; i < o; ++i) {
            for (Index a = 0; a < v; ++a) {
                add(x.fock(i, o + a), gap(x, i, a));
                for (Index j = 0; j < i; ++j) {
                    for (Index b = 0; b < a; ++b) {
                        add(R(integral(x, i, a, x, j, b) - integral(x, i, b, x, j, a)),
                            R(gap(x, i, a) + gap(x, j, b)));
                    }
                }
                const auto& y = r.space.spins[1];
                for (Index j = 0; s == 0 && j < y.occupied.columns(); ++j) {
                    for (Index b = 0; b < y.virtuals.columns(); ++b) {
                        add(integral(x, i, a, y, j, b), R(gap(x, i, a) + gap(y, j, b)));
                    }
                }
            }
        }
    }
    return unit * sum;
}

// MP2-EQ-119: the correlation energy in the second row of the solver. Returns |X| over the
// planned budget. That budget counts spacings of the energies, while both programs form f_ia
// and the integrals with errors of spacings of the largest integral, which is more where all of
// them are small. For the systems that miss it, `planned` is false and `rounding` is added; the
// owner accepted this second gate for them on 2026-12-27: docs/verification/mp2.md, "Second gate".
template <RealScalar R>
R first_step(const std::string& name, const Molecular<R>& m, const ScfReference<R>& r,
             const Mp2Result<R>& second, bool planned = true) {
    SolverOptions<R> options;
    options.residual = options.energy_change = R(1000); // stop at the second evaluation
    const auto solution = solve(r.space, m.backend, options);
    const auto& open = second.open_shell.value();
    if (solution.history.empty()) { // no excitation at all
        check(second.correlation == R(0), name + ": an energy without an excitation");
        return R(0);
    }
    check(solution.history.size() == 2, name + ": rows of the solver");
    const R x = product_of_singles(m, r);
    const R budget = R(256) * eps<R>() *
                     (math::abs(open.singles) + math::abs(second.same_spin) +
                      math::abs(second.opposite_spin) + math::abs(x));
    const R off = solution.history[1].correlation_energy - (second.correlation + x);
    std::cout << scalar_traits<R>::name << ' ' << name << ": E(2) "
              << format_decimal(second.correlation) << " X " << format_decimal(x)
              << " first CC step off by " << format_decimal(off) << " budget "
              << format_decimal(budget);
    if (planned) {
        check(math::abs(off) <= budget, name + ": the first CC step");
    } else {
        const R limit = budget + rounding(m, r);
        std::cout << (math::abs(off) <= budget ? " met" : " MISSED") << ", second gate "
                  << format_decimal(limit);
        check(math::abs(off) <= limit, name + ": the first CC step beyond the second gate");
    }
    std::cout << '\n';
    return budget == R(0) ? R(0) : R(math::abs(x) / budget);
}

// B_S and B_c of docs/verification/scf.md, "Comparisons and their budgets".
template <RealScalar R> struct Budgets {
    R total, component, spectrum; // B_S + B_c, B_c, W
};
template <RealScalar R> Budgets<R> budgets(const Mp2Result<R>& r, const Molecular<R>& m) {
    const auto defaults = scf::default_options<R>();
    const auto norm = [](const linalg::Vector<R>& e, Index occupied) {
        R sum(0);
        for (Index i = 0; i < occupied; ++i) {
            sum += e(i) * e(i);
        }
        return R(math::sqrt(sum));
    };
    const auto& alpha = r.open_shell ? r.open_shell->energies[0] : m.result.orbital_energies;
    const auto& beta = r.open_shell            ? r.open_shell->energies[1]
                       : m.result.unrestricted ? m.result.unrestricted->orbital_energies_beta
                                               : m.result.orbital_energies;
    const R w = norm(alpha, m.problem.n_alpha) + norm(beta, m.problem.n_beta);
    const R scf = R(2) * w * r.metric + R(256) * eps<R>() * math::abs(m.result.total) +
                  R(2) * defaults.energy_change;
    const R component =
        R(16) * defaults.orbital_gradient + R(8) * r.metric * math::abs(r.correlation);
    return {R(scf + component), component, w};
}

template <RealScalar R>
void same_energies(const std::string& name, const Mp2Result<R>& a, const Mp2Result<R>& b,
                   const R& total, const R& component) {
    const auto parts = [](const Mp2Result<R>& r) -> std::array<R, 5> {
        const bool open = r.open_shell.has_value();
        return {open ? r.open_shell->spin_singles[0] : R(0),
                open ? r.open_shell->spin_singles[1] : R(0), r.alpha_alpha, r.beta_beta,
                r.opposite_spin};
    };
    const auto x = parts(a), y = parts(b);
    R worst(0);
    for (std::size_t i = 0; i < 5; ++i) {
        worst = math::max(worst, R(math::abs(R(x[i] - y[i]))));
    }
    const R off = math::abs(R(a.total - b.total));
    std::cout << scalar_traits<R>::name << ' ' << name << ": total differs by "
              << format_decimal(off) << " budget " << format_decimal(total) << ", components by "
              << format_decimal(worst) << " budget " << format_decimal(component) << '\n';
    check(off <= total && worst <= component, name + ": energies differ");
}

template <RealScalar R> void with_cc(const char* recipe_name, bool symmetric) {
    const Recipe& r = recipe(recipe_name);
    const Molecular<R> m(r, Setup{rohf, 0, symmetric});
    for (Index frozen = 0; frozen <= std::min<Index>(1, r.n_beta); ++frozen) {
        const std::string name = std::string(recipe_name) + (symmetric ? ", symmetry" : "") +
                                 ", core " + std::to_string(frozen);
        const auto reference = m.make(Formulation::spin_orbital, frozen);
        const auto second = second_order(m, frozen);
        same_reference<R>(name, second, reference);
        // One alpha pair with 7.5e-6 hartree; no double and no single beyond the SCF residual.
        // binary128 and MPFR meet the planned budget for the first.
        const bool small =
            r.name == "lih-triplet" && frozen == 1 && scalar_traits<R>::precision() <= 53;
        const bool nothing = r.name == "heh-full" || r.name == "h2+";
        first_step<R>(name, m, reference, second, !small && !nothing);
        if (nothing) {
            check(second.same_spin == R(0) && second.opposite_spin == R(0) &&
                      math::abs(second.correlation) <= budgets(second, m).component,
                  name + ": one electron or one orbital for each");
        }
    }
}

// The same molecule with its group and without. For C3 a pair of complex conjugate species
// couples occupied and virtual orbitals of different rows.
template <RealScalar R> void on_and_off(const char* recipe_name, const std::string& group) {
    Recipe r = recipe(recipe_name);
    if (group == "C3") { // one closed copy of the pair and an open orbital of the other species
        r.charge = 0;
        r.n_alpha = 5;
        r.n_beta = 4;
    }
    const Molecular<R> on(r, Setup{rohf, 0, true}), off(r, Setup{rohf, 0});
    check(on.symmetric->group.name == group, std::string(recipe_name) + ": group");
    for (Index frozen = 0; frozen <= std::min<Index>(1, r.n_beta); ++frozen) {
        const auto x = second_order(on, frozen), y = second_order(off, frozen);
        const auto b = budgets(x, on);
        same_energies<R>(std::string(recipe_name) + ", " + group + " on and off, core " +
                             std::to_string(frozen),
                         x, y, b.total, b.component);
        check(x.forbidden > 0 || x.candidates <= 1, "nothing is masked: the test is empty");
    }
    if (group != "C3") {
        return;
    }
    const auto reference = on.make(Formulation::spin_orbital, 0);
    const auto& blocks = on.symmetric->adapted.blocks;
    R across(0);
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& space = reference.space.spins[s];
        const auto& labels = reference.orbitals[s].labels;
        const auto [o, v] = space.counts();
        for (Index i = 0; i < o; ++i) {
            for (Index a = o; a < o + v; ++a) {
                const auto &p = labels[static_cast<std::size_t>(i)],
                           &q = labels[static_cast<std::size_t>(a)];
                if (blocks[p.species].paired && p.species == q.species && p.row != q.row) {
                    across += space.fock(i, a) * space.fock(i, a) /
                              (space.energies(a) - space.energies(i));
                }
            }
        }
    }
    const auto energies = second_order(on, 0);
    const R all = -energies.open_shell->singles;
    std::cout << scalar_traits<R>::name << ' ' << recipe_name << ": singles between rows "
              << format_decimal(across) << " of " << format_decimal(all) << '\n';
    // Leaving them out is seen in binary64; the budget of binary32 is too wide for it.
    check(across > all / R(64) && (scalar_traits<R>::precision() < 53 ||
                                   across > R(8) * budgets(energies, on).component),
          "no singles between different rows: the test is empty");
}

// A second start: the occupied orbitals of the solution, each mixed with a virtual one.
template <RealScalar R> void two_starts(const char* recipe_name) {
    const Molecular<R> m(recipe(recipe_name), Setup{rohf, 0});
    const Index k = m.problem.overlap.rows(), a = m.problem.n_alpha,
                n = m.result.coefficients.columns();
    scf::ScfGuess<R> guess{Matrix<R>(k, a)};
    for (Index i = 0; i < a; ++i) {
        for (Index mu = 0; mu < k; ++mu) {
            guess.occupied(mu, i) = (R(12) * m.result.coefficients(mu, i) +
                                     R(5) * m.result.coefficients(mu, i + a < n ? i + a : i)) /
                                    R(i + a < n ? 13 : 17);
        }
    }
    const auto second = scf::solve<R>(m.problem, m.options, guess);
    check(second.history.front().total_energy != m.result.history.front().total_energy,
          "the same start");
    const auto x = second_order(m, 0);
    const auto y = posthf::mp2<R>({m.problem, second, m.options}, {});
    const auto b = budgets(x, m);
    same_energies<R>(std::string(recipe_name) + ", two starts", x, y, b.total, b.component);
}

// One determinant that solves ROHF and UHF, for nitrogen in this basis.
template <RealScalar R> void unrestricted() {
    const Recipe& r = recipe("n");
    const Molecular<R> a(r, Setup{rohf, 1}), b(r, Setup{uhf, 1});
    const auto& x = a.result.restricted_open.value();
    const auto& y = b.result.unrestricted.value();
    const R rough = R(8) * math::sqrt(eps<R>());
    for (Index q = 0; q < x.density_alpha.columns(); ++q) {
        for (Index p = 0; p < x.density_alpha.rows(); ++p) {
            check(near<R>(x.density_alpha(p, q), y.density_alpha(p, q), rough) &&
                      near<R>(x.density_beta(p, q), y.density_beta(p, q), rough),
                  "ROHF and UHF of nitrogen have other occupied spaces");
        }
    }
    for (const Index frozen : {0, 1}) {
        const auto s = second_order(a, frozen), t = second_order(b, frozen);
        const auto limit = budgets(s, a);
        same_energies<R>("n, ROHF against UHF, core " + std::to_string(frozen), s, t, limit.total,
                         limit.component);
    }
}

// A closed shell given as ROHF: the doubles of RHF, and singles within MP2-EQ-120.
template <RealScalar R> void closed_shell(const char* recipe_name) {
    const Recipe& r = recipe(recipe_name);
    const Molecular<R> a(r, Setup{rohf, 0}), b(r, Setup{rhf, 0});
    const auto x = second_order(a, 0), y = second_order(b, 0);
    const auto limit = budgets(y, b);
    same_energies<R>(std::string(recipe_name) + " as ROHF against RHF", x, y, limit.total,
                     limit.component);
    const auto& open = x.open_shell.value();
    for (std::size_t s = 0; s < 2; ++s) {
        const R bound = (R(1) + R(256) * eps<R>()) * open.fock_coupling[s] * open.fock_coupling[s] /
                        *(s == 0 ? x.alpha : x.beta).gap;
        std::cout << scalar_traits<R>::name << ' ' << recipe_name << ": singles "
                  << format_decimal(open.spin_singles[s]) << " bound " << format_decimal(bound)
                  << '\n';
        check(open.spin_singles[s] <= R(0) && -open.spin_singles[s] <= bound,
              "the bound of the singles of a closed shell");
    }
}

template <RealScalar R> void molecules() {
    for (const char* name : {"beh", "lih-triplet", "heh-full"}) {
        with_cc<R>(name, false);
        with_cc<R>(name, true);
    }
    with_cc<R>("h2+", false);
    on_and_off<R>("beh", "Cinfv");
    on_and_off<R>("lih-triplet", "Cinfv");
    two_starts<R>("beh");
    unrestricted<R>();
    closed_shell<R>("lih");
    if (scalar_traits<R>::precision() > 53) {
        return; // for the time of the test
    }
    on_and_off<R>("nh", "Cinfv");
    on_and_off<R>("n-large", "O(3)");
    on_and_off<R>("ch3", "D3h");
    on_and_off<R>("lih6", "C3");
    with_cc<R>("ch3", true);
    with_cc<R>("lih6", true);
    closed_shell<R>("h2o");
}

#if defined(MAHOQC_ENABLE_BINARY128)
// binary64 against binary128. The budget of convergence is that of binary64.
void two_types() {
    using Narrow = std::type_identity_t<Binary64>;
    using Wide = std::type_identity_t<Binary128>;
    for (const char* name : {"beh", "lih-triplet"}) {
        const Molecular<Narrow> a(recipe(name), Setup{rohf, 1});
        const Molecular<Wide> b(recipe(name), Setup{rohf, 1});
        const auto x = second_order(a, 1);
        const auto y = second_order(b, 1);
        const auto limit = budgets(x, a);
        const auto& s = a.result.overlap_eigenvalues;
        const Narrow rounding = Narrow(32) * math::from_integer<Narrow>(s.size()) * eps<Narrow>() *
                                (s(s.size() - 1) / s(0)) * math::max(Narrow(1), limit.spectrum);
        const auto off = [](const Narrow& p, const Wide& q) -> Narrow {
            return math::abs(math::convert<Narrow>(Wide(math::convert<Wide>(p) - q)));
        };
        const auto& p = x.open_shell.value();
        const auto& q = y.open_shell.value();
        const Narrow total = off(x.total, y.total);
        Narrow worst = math::max(off(p.spin_singles[0], q.spin_singles[0]),
                                 off(p.spin_singles[1], q.spin_singles[1]));
        for (const Narrow& z : {off(x.alpha_alpha, y.alpha_alpha), off(x.beta_beta, y.beta_beta),
                                off(x.opposite_spin, y.opposite_spin)}) {
            worst = math::max(worst, z);
        }
        std::cout << name << ", binary64 against binary128: total differs by "
                  << format_decimal(total) << " budget "
                  << format_decimal(Narrow(limit.total + rounding)) << ", components by "
                  << format_decimal(worst) << " budget "
                  << format_decimal(Narrow(limit.component + rounding)) << '\n';
        check(total <= limit.total + rounding && worst <= limit.component + rounding,
              std::string(name) + ": the two types differ");
    }
}
#endif

// NH2, 2B1, 6-31G, 1.013 angstrom, 103.2 degrees, one frozen orbital: table 1 of Knowles et
// al. (1991), printed with six decimal places. The limit is half a unit of the last one and 1e-9.
template <RealScalar R> void published(const std::string& data) {
    basis::DataLocation library;
    library.environment_value = data;
    const Recipe nh2{
        "nh2",
        {{"N", {"0", "0", "0"}},
         {"H", {"1.50021855902478644239847278871", "0", "1.18905857789129001224275295872"}},
         {"H", {"-1.50021855902478644239847278871", "0", "1.18905857789129001224275295872"}}},
        {},
        0,
        5,
        4,
        rohf,
        1};
    // Of the species in use a1 has 7 copies, that odd in x 4 and that odd in y 2.
    const auto occupations = [](const std::vector<scf::SpeciesBlock>& blocks) {
        scf::Allocation all;
        for (const auto& b : blocks) {
            all.push_back(b.copies == 7   ? std::array<Index, 2>{3, 3}
                          : b.copies == 4 ? std::array<Index, 2>{1, 1}
                          : b.copies == 2 ? std::array<Index, 2>{1, 0}
                                          : std::array<Index, 2>{0, 0});
        }
        return all;
    };
    const Molecular<R> m(
        nh2, Setup{rohf, 1, true, Formulation::spin_orbital, &library, "6-31g", occupations});
    const auto second = second_order(m, 1);
    same_reference<R>("nh2", second, m.reference);
    const R share = first_step<R>("nh2", m, m.reference, second);
    check(share > R(1000), "nh2: X is not far above the budget");
    const R half = parse_decimal<R>("0.501e-6");
    std::cout << "nh2: SCF " << format_decimal(m.result.total) << " correlation "
              << format_decimal(second.correlation) << " |X| over budget " << format_decimal(share)
              << '\n';
    check(near<R>(m.result.total, parse_decimal<R>("-55.530177"), half), "nh2: published SCF");
    check(near<R>(second.correlation, parse_decimal<R>("-0.087095"), half),
          "nh2: published second order");
    // The other energy of the same table, inside the three classes, is refused by this limit.
    check(!near<R>(second.correlation, parse_decimal<R>("-0.087211"), half), "nh2: ROMP2");
}

// Li3, 2B2, 6-31G* with Cartesian d functions, two sides of 2.856 angstrom with 74.30 degrees
// between them, all electrons: table XII of Lauderdale et al. (1992), total energy with six
// decimal places. Three orbitals of a1 (19 copies) and two or one of the odd species in the plane
// (14). The integrals take most of the time, about a minute with sanitizers: a long check.
template <RealScalar R> void published_li3(const std::string& data) {
    basis::DataLocation library;
    library.environment_value = data;
    const char *const x = "3.25930362247921706486812974563", *const z =
                                                                 "4.30176393603174204875287869158";
    const Recipe li3{
        "li3",
        {{"Li", {"0", "0", "0"}}, {"Li", {x, "0", z}}, {"Li", {std::string("-") + x, "0", z}}},
        {},
        0,
        5,
        4,
        rohf,
        0,
        {{0, 0, {"1"}, {"1"}, "basis"}}}; // unused, asks for Cartesian functions
    const auto occupations = [](const std::vector<scf::SpeciesBlock>& blocks) {
        scf::Allocation all;
        for (const auto& b : blocks) {
            all.push_back(b.copies == 19   ? std::array<Index, 2>{3, 3}
                          : b.copies == 14 ? std::array<Index, 2>{2, 1}
                                           : std::array<Index, 2>{0, 0});
        }
        return all;
    };
    const Molecular<R> m(
        li3, Setup{rohf, 0, true, Formulation::spin_orbital, &library, "6-31g*", occupations});
    const auto second = second_order(m, 0);
    same_reference<R>("li3", second, m.reference);
    std::cout << "li3: " << m.problem.overlap.rows() << " functions, SCF "
              << format_decimal(m.result.total) << " total " << format_decimal(second.total)
              << '\n';
    check(near<R>(second.total, parse_decimal<R>("-22.333167"), parse_decimal<R>("0.501e-6")),
          "li3: published total energy");
}
} // namespace

// Usage: test_rohf_mp2 binary32|binary64|binary128|mpfr | published|published-li3 DATA_DIRECTORY
int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string_view mode = argc > 1 ? argv[1] : "";
        if (mode == "binary32") {
            records<Binary32>(false);
            records<Binary32>(true);
            overflow<Binary32>();
            molecules<Binary32>();
        } else if (mode == "binary64") {
            records<Binary64>(false);
            records<Binary64>(true);
            overflow<Binary64>();
            molecules<Binary64>();
        } else if (mode == "published" && argc == 3) {
            published<Binary64>(argv[2]);
        } else if (mode == "published-li3" && argc == 3) {
            published_li3<Binary64>(argv[2]);
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (mode == "binary128") {
            records<Binary128>(false);
            records<Binary128>(true);
            overflow<Binary128>();
            molecules<Binary128>();
            two_types();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (mode == "mpfr") {
            records<MultiPrecision>(false);
            records<MultiPrecision>(true);
            overflow<MultiPrecision>();
            with_cc<MultiPrecision>("lih-triplet", false);
            on_and_off<MultiPrecision>("lih-triplet", "Cinfv");
#endif
        } else {
            check(false, "wrong arguments");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

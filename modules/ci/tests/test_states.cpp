// M8 part D: transition matrices, natural orbitals, condition matrices and
// invariances of CI states (docs/verification/rdm.md).
// Usage: test_ci_states [mpfr | --dump]. The dump is checked by
// tools/reference/rdm-oracle.py --states.
#include "density_cases.hpp"
#include "density_kernel.hpp"
#include "density_reference.hpp"

#include "instantiation.hpp"

#include "mahoqc/ci/solver.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/rdm/limits.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <complex>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

// The library contains the real types only.
namespace mahoqc::rdm {
MAHOQC_RDM_INSTANTIATE(std::type_identity_t<ComplexBinary64>);
} // namespace mahoqc::rdm

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using testing::Case;
using testing::convert;
using testing::density_cases;
using testing::integers;
using testing::Pattern;
using testing::Space;
using Complex = std::type_identity_t<ComplexBinary64>;
using Real64 = std::type_identity_t<Binary64>;

void require(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename Action> void refuses(Action action, const char* what) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == ErrorKind::internal_error,
                std::string("wrong error kind: ") + what);
        return;
    }
    throw std::runtime_error(std::string("missing refusal: ") + what);
}

template <typename Scalar> Scalar conjugate(const Scalar& value) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return std::conj(value);
    } else {
        return value;
    }
}

template <typename Scalar> rdm::RealOf<Scalar> magnitude(const Scalar& value) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return math::sqrt(std::norm(value));
    } else {
        return math::abs<Scalar>(value);
    }
}

// Real integers, or complex ones with parts from two seeds.
template <typename Scalar> linalg::Vector<Scalar> state(Index dimension, std::uint64_t seed) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        const std::vector<Index> re = integers(dimension, seed),
                                 im = integers(dimension, seed + 100);
        linalg::Vector<Scalar> result(dimension);
        for (Index i = 0; i < dimension; ++i) {
            const auto at = static_cast<std::size_t>(i);
            result(i) =
                Scalar(math::from_integer<Binary64>(re[at]), math::from_integer<Binary64>(im[at]));
        }
        return result;
    } else {
        return convert<Scalar>(integers(dimension, seed));
    }
}

template <typename Scalar>
rdm::TransitionMatrix<Scalar>
transition_of(const CiSpace& bra_space, const linalg::Vector<Scalar>& bra, const CiSpace& ket_space,
              const linalg::Vector<Scalar>& ket) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return ci::detail::build_transition<Scalar>(bra_space, bra.view(), ket_space, ket.view(),
                                                    {3, 2});
    } else {
        return transition_density<Scalar>(bra_space, bra.view(), ket_space, ket.view());
    }
}

template <typename Scalar>
rdm::DensityMatrix<Scalar> density_of(const CiSpace& space, const linalg::Vector<Scalar>& column,
                                      Index order) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return ci::detail::build_density<Scalar>(space, column.view(), order, {3, 2});
    } else {
        return reduced_density<Scalar>(space, column.view(), order);
    }
}

template <typename Scalar>
std::vector<rdm::NaturalOrbitals<Scalar>> natural(const rdm::DensityMatrix<Scalar>& one) {
    const auto summed = rdm::spin_sum_one(one);
    return rdm::natural_orbitals<Scalar>(summed.view(), one.labels());
}

struct Pair {
    std::string name;
    Case bra, ket;
};

// Every space with itself and with each space over the same orbitals and
// electrons that differs in label, in the CI model or in the total spin.
std::vector<Pair> pairs() {
    std::vector<Pair> result;
    for (const Case& item : density_cases()) {
        result.push_back({item.name + "/same", item, item});
        const auto add = [&](const Case& other, const std::string& kind) {
            if (Space(other).value.dimension() > 0) {
                result.push_back({item.name + "/" + kind, item, other});
            }
        };
        for (const LabelCode label : item.orbitals.label_order) {
            if (label != item.target) {
                Case other = item;
                other.target = label;
                add(other, "label-" + std::to_string(label));
            }
        }
        if (item.model == Model::cis || item.model == Model::cisd) {
            Case other = item;
            other.model = item.model == Model::cis ? Model::cisd : Model::cis;
            add(other, "model");
        }
        const Index projection = std::max(item.alpha_electrons, item.beta_electrons) * 2 -
                                 (item.alpha_electrons + item.beta_electrons);
        if (item.twice_spin >= projection + 2) {
            Case other = item;
            other.twice_spin -= 2;
            add(other, "spin");
        }
    }
    return result;
}

// <a_P Psi | a_Q Phi> by single annihilations on the determinants.
template <typename Scalar>
Scalar reference_element(const std::vector<Pattern>& bra_patterns,
                         const linalg::Vector<Scalar>& bra,
                         const std::unordered_map<Pattern, Scalar>& ket, Index p, Index q) {
    const auto sign = [](Pattern pattern, Index orbital) -> bool {
        return std::popcount(pattern & ((Pattern{1} << orbital) - 1)) % 2 != 0;
    };
    Scalar total(0);
    for (std::size_t i = 0; i < bra_patterns.size(); ++i) {
        const Pattern pattern = bra_patterns[i];
        if ((pattern >> p & 1) == 0) {
            continue;
        }
        const Pattern rest = pattern ^ (Pattern{1} << p);
        if ((rest >> q & 1) != 0) {
            continue;
        }
        const auto found = ket.find(rest | (Pattern{1} << q));
        if (found != ket.end()) {
            const Scalar term = conjugate(bra(static_cast<Index>(i))) * found->second;
            total += sign(rest, p) == sign(rest, q) ? term : Scalar(-term);
        }
    }
    return total;
}

// Integer states: every element, the trace against the overlap, the exchange of the
// states and small chunks and tiles, all exact.
template <typename Scalar> void exact_transitions() {
    std::map<std::string, Index> kinds;
    for (const Pair& pair : pairs()) {
        const Space bra_space(pair.bra), ket_space(pair.ket);
        const auto bra = state<Scalar>(bra_space.value.dimension(), 1);
        const auto ket = state<Scalar>(ket_space.value.dimension(), 2);
        const Index n = bra_space.alpha.orbital_count();
        const auto bra_patterns = testing::determinants(bra_space.value);
        const auto ket_patterns = testing::determinants(ket_space.value);
        std::unordered_map<Pattern, Scalar> values;
        for (std::size_t i = 0; i < ket_patterns.size(); ++i) {
            values.emplace(ket_patterns[i], ket(static_cast<Index>(i)));
        }
        Scalar overlap(0);
        for (std::size_t i = 0; i < bra_patterns.size(); ++i) {
            if (const auto found = values.find(bra_patterns[i]); found != values.end()) {
                overlap += conjugate(bra(static_cast<Index>(i))) * found->second;
            }
        }
        const auto matrix = transition_of<Scalar>(bra_space.value, bra, ket_space.value, ket);
        const auto exchanged = transition_of<Scalar>(ket_space.value, ket, bra_space.value, bra);
        require(matrix.orbitals() == n &&
                    matrix.electrons() ==
                        rdm::Electrons{pair.bra.alpha_electrons, pair.bra.beta_electrons},
                pair.name + ": description");
        bool nonzero = false;
        for (const auto spin : {rdm::Spin::alpha, rdm::Spin::beta}) {
            const Index first = spin == rdm::Spin::alpha ? 0 : n;
            for (Index q = 0; q < n; ++q) {
                for (Index p = 0; p < n; ++p) {
                    const Scalar expected =
                        reference_element<Scalar>(bra_patterns, bra, values, first + p, first + q);
                    nonzero = nonzero || expected != Scalar(0);
                    require(matrix.block(spin)(p, q) == expected, pair.name + ": element");
                    require(exchanged.block(spin)(q, p) == conjugate(expected),
                            pair.name + ": exchange of the states");
                    const auto labels = pair.bra.orbitals.labels;
                    require((labels[static_cast<std::size_t>(p)] ^
                             labels[static_cast<std::size_t>(q)]) ==
                                    (pair.bra.target ^ pair.ket.target) ||
                                expected == Scalar(0),
                            pair.name + ": selection rule");
                }
            }
            const Index electrons =
                spin == rdm::Spin::alpha ? pair.bra.alpha_electrons : pair.bra.beta_electrons;
            require(matrix.trace(spin) ==
                        Scalar(math::from_integer<rdm::RealOf<Scalar>>(electrons)) * overlap,
                    pair.name + ": trace and overlap");
        }
        if (nonzero) {
            const std::string kind = pair.name.substr(pair.name.find('/') + 1, 5);
            ++kinds[kind];
            kinds["dimension"] += bra.size() != ket.size() ? 1 : 0;
        }
        for (const ci::detail::DensityLimits limits :
             {ci::detail::DensityLimits{1, 1}, {2, 3}, {5, 2}, {1000, 1}}) {
            const auto other = ci::detail::build_transition<Scalar>(
                bra_space.value, bra.view(), ket_space.value, ket.view(), limits);
            for (const auto spin : {rdm::Spin::alpha, rdm::Spin::beta}) {
                for (Index q = 0; q < n; ++q) {
                    for (Index p = 0; p < n; ++p) {
                        require(other.block(spin)(p, q) == matrix.block(spin)(p, q),
                                pair.name + ": chunk or tile boundary");
                    }
                }
            }
        }
    }
    require(kinds["same"] > 50 && kinds["label"] > 50 && kinds["model"] > 10 && kinds["spin"] > 5 &&
                kinds["dimension"] > 50,
            "number of pairs with nonzero transition matrices");
}

// More than one chunk and more than one tile of the library's own sizes: 300
// orbitals give 300 columns, and 12376 strings of the other spin the rows.
void library_boundaries() {
    ActiveOrbitals wide{
        std::vector<OrbitalClass>(300, OrbitalClass::active), std::vector<LabelCode>(300, 0), {0}};
    ActiveOrbitals tall{
        std::vector<OrbitalClass>(17, OrbitalClass::active), std::vector<LabelCode>(17, 0), {0}};
    const auto steps = density_steps(300, {1, 0}, 1);
    require(steps.size() == 1 && steps[0].tile == density_tile_columns * density_tile_columns,
            "a case beyond one tile");
    require(density_steps(17, {1, 6}, 1)[1].chunk == density_chunk_rows * 17,
            "a case beyond one chunk");
    {
        const StringSpace alpha(wide, 1), beta(wide, 0);
        const CiSpace space(alpha, beta, Model::fci, 1, 0);
        const auto bra = state<Binary64>(300, 1), ket = state<Binary64>(300, 2);
        const auto matrix = transition_density<Binary64>(space, bra.view(), space, ket.view());
        for (Index q = 0; q < 300; ++q) {
            for (Index p = 0; p < 300; ++p) {
                require(matrix.block(rdm::Spin::alpha)(p, q) == bra(p) * ket(q),
                        "element beyond one tile");
            }
        }
    }
    const StringSpace alpha(tall, 1), beta(tall, 6);
    const CiSpace space(alpha, beta, Model::fci, 5, 0);
    const auto bra = state<Binary64>(space.dimension(), 1);
    const auto ket = state<Binary64>(space.dimension(), 2);
    const auto matrix = transition_density<Binary64>(space, bra.view(), space, ket.view());
    const auto patterns = testing::determinants(space);
    std::unordered_map<Pattern, Binary64> values;
    for (std::size_t i = 0; i < patterns.size(); ++i) {
        values.emplace(patterns[i], ket(static_cast<Index>(i)));
    }
    for (const Index first : {0, 17}) {
        const auto block = matrix.block(first == 0 ? rdm::Spin::alpha : rdm::Spin::beta);
        for (const auto& [p, q] : {std::pair<Index, Index>{0, 0}, {3, 11}, {16, 2}, {16, 16}}) {
            require(block(p, q) ==
                        reference_element<Binary64>(patterns, bra, values, first + p, first + q),
                    "element beyond one chunk");
        }
    }
}

void refusals() {
    using enum OrbitalClass;
    const Case base{"base",
                    testing::orbitals_of({closed, open, virtual_orbital, virtual_orbital},
                                         {0, 1, 0, 1}, {0, 1}),
                    2,
                    1,
                    Model::cisd,
                    1,
                    0};
    Case full = base;
    full.model = Model::fci;
    full.orbitals.classes.assign(4, active);
    const auto with = [&](auto change, const Case& from) {
        const Space space(from);
        const auto column = state<Binary64>(space.value.dimension(), 1);
        Case other = from;
        change(other);
        const Space different(other);
        const auto ket = state<Binary64>(different.value.dimension(), 1);
        refuses([&] { transition_of<Binary64>(space.value, column, different.value, ket); },
                "spaces that do not fit");
        refuses([&] { transition_of<Binary64>(different.value, ket, space.value, column); },
                "spaces that do not fit, exchanged");
        refuses([&] { transition_trace_limit<Binary64>(space.value, different.value); },
                "limit for spaces that do not fit");
    };
    with([](Case& c) { c.orbitals.labels = {0, 1, 1, 0}; }, base);
    with([](Case& c) { c.orbitals.label_order = {1, 0}; }, base);
    with([](Case& c) { std::swap(c.orbitals.classes[1], c.orbitals.classes[2]); }, base);
    with(
        [](Case& c) {
            c.orbitals.classes.push_back(virtual_orbital);
            c.orbitals.labels.push_back(0);
        },
        base);
    with([](Case& c) { std::swap(c.alpha_electrons, c.beta_electrons); }, base);
    with(
        [](Case& c) {
            c.beta_electrons = 2;
            c.twice_spin = 0;
        },
        full);
    const Space space(base);
    const auto column = state<Binary64>(space.value.dimension(), 1);
    const linalg::Vector<Binary64> shorter(column.size() - 1), longer(column.size() + 1);
    for (const auto* wrong : {&shorter, &longer}) {
        refuses([&] { transition_of<Binary64>(space.value, *wrong, space.value, column); },
                "length of the bra");
        refuses([&] { transition_of<Binary64>(space.value, column, space.value, *wrong); },
                "length of the ket");
    }
}

// States of opposite parity under the exchange of the two spins, such as a singlet
// and a triplet at projection zero: the spin blocks are opposite and the spin
// sum, the matrix of a spin-free operator, vanishes. Exact for integers.
void opposite_parity() {
    Index checked = 0;
    for (const Case& item : density_cases()) {
        if (item.alpha_electrons != item.beta_electrons || item.alpha_electrons == 0) {
            continue;
        }
        const Space space(item);
        const Index n = space.alpha.orbital_count();
        const auto patterns = testing::determinants(space.value);
        std::array<linalg::Vector<Binary64>, 2> states;
        for (std::size_t odd = 0; odd < 2; ++odd) {
            states[odd] = state<Binary64>(space.value.dimension(), 5 + odd);
            for (std::size_t i = 0; i < patterns.size(); ++i) {
                const Pattern other =
                    (patterns[i] & ((Pattern{1} << n) - 1)) << n | patterns[i] >> n;
                const Index j = std::ranges::find(patterns, other) - patterns.begin();
                if (std::ssize(patterns) > j && static_cast<std::size_t>(j) >= i) {
                    const Real64 value = states[odd](static_cast<Index>(i));
                    states[odd](j) = odd == 0                           ? value
                                     : static_cast<std::size_t>(j) == i ? Real64(0)
                                                                        : -value;
                }
            }
        }
        const auto matrix = transition_of<Binary64>(space.value, states[0], space.value, states[1]);
        bool nonzero = false;
        for (Index q = 0; q < n; ++q) {
            for (Index p = 0; p < n; ++p) {
                const Real64 alpha = matrix.block(rdm::Spin::alpha)(p, q);
                require(alpha + matrix.block(rdm::Spin::beta)(p, q) == Real64(0),
                        item.name + ": spin sum between opposite parities");
                nonzero = nonzero || alpha != Real64(0);
            }
        }
        checked += nonzero ? 1 : 0;
    }
    require(checked > 10, "number of pairs of opposite parity");
}

// A generous multiple of the rounding of a sum over the determinants, like the
// starting scale of the design; `size` counts further terms.
template <RealScalar R> R rounding(Index determinants, Index orbitals, Index size) {
    return R(32) * scalar_traits<R>::epsilon() * math::sqrt(math::from_integer<R>(determinants)) *
           math::from_integer<R>(orbitals * size);
}

struct Tables {
    ReplacementTable alpha, beta;
    explicit Tables(const Space& space)
        : alpha(space.alpha, space.value.alpha_groups()),
          beta(space.beta, space.value.beta_groups()) {}
};

// Roots of the M7 solver of every label of one catalogue, with unequal numbers of
// roots, and of two total spins at the same projection.
template <RealScalar R> void solved_pairs() {
    struct Solved {
        Case item;
        Index dimension;
        linalg::Matrix<R> columns;
    };
    Index mixed = 0, spin_pairs = 0, natural = 0;
    for (const std::string_view name :
         {"fci-doublet-c2v:1", "fci-singlet-six-c2v:0", "rhf-cisd-singlet:0"}) {
        const auto list = density_cases();
        const Case base = *std::ranges::find(list, name, &Case::name);
        const testing::TestHamiltonian<R> hamiltonian(base.orbitals);
        std::vector<Solved> solved;
        for (const Index spin : {base.twice_spin, base.twice_spin + 2}) {
            for (const LabelCode label : base.orbitals.label_order) {
                Case item = base;
                item.twice_spin = spin;
                item.target = label;
                const Space space(item);
                const Index available = count_states(space.value, spin).spin_states;
                if (available == 0) {
                    continue;
                }
                const Tables tables(space);
                SolverOptions<R> options;
                options.roots = std::min<Index>(available, 1 + std::ssize(solved) % 3);
                auto result = solve_block<R>(space.value, {tables.alpha, tables.beta},
                                             hamiltonian.value, options);
                solved.push_back({item, space.value.dimension(), std::move(result.roots.vectors)});
            }
        }
        for (std::size_t a = 0; a < solved.size(); ++a) {
            const Solved& bra = solved[a];
            const Space bra_space(bra.item);
            const Index n = bra_space.alpha.orbital_count();
            for (std::size_t b = a; b < solved.size(); ++b) {
                const Solved& ket = solved[b];
                const Space ket_space(ket.item);
                const Index larger = std::max(bra.dimension, ket.dimension);
                const Index electrons = base.alpha_electrons + base.beta_electrons;
                for (Index i = 0; i < bra.columns.columns(); ++i) {
                    for (Index j = a == b ? i : 0; j < ket.columns.columns(); ++j) {
                        const auto left = bra.columns.view().column(i);
                        const auto right = ket.columns.view().column(j);
                        const auto matrix =
                            transition_density<R>(bra_space.value, left, ket_space.value, right);
                        const auto back =
                            transition_density<R>(ket_space.value, right, bra_space.value, left);
                        // Only spaces with the same determinants have an overlap here.
                        R overlap(0);
                        if (bra.item.target == ket.item.target) {
                            require(bra.dimension == ket.dimension, "equal determinants");
                            for (Index d = 0; d < bra.dimension; ++d) {
                                overlap += left(d) * right(d);
                            }
                        }
                        const R allowed = rounding<R>(larger, n, electrons);
                        for (const auto spin : {rdm::Spin::alpha, rdm::Spin::beta}) {
                            const R count = math::from_integer<R>(spin == rdm::Spin::alpha
                                                                      ? base.alpha_electrons
                                                                      : base.beta_electrons);
                            const R trace = matrix.trace(spin);
                            require(bra.item.target == ket.item.target || trace == R(0),
                                    "trace between labels");
                            require(math::abs<R>(trace - count * overlap) <= allowed,
                                    "trace of solver states");
                            for (Index q = 0; q < n; ++q) {
                                for (Index p = 0; p < n; ++p) {
                                    require(math::abs<R>(matrix.block(spin)(p, q) -
                                                         back.block(spin)(q, p)) <= allowed,
                                            "exchange of solver states");
                                }
                            }
                        }
                        if (bra.item.twice_spin != ket.item.twice_spin) {
                            R largest(0);
                            for (Index q = 0; q < n; ++q) {
                                for (Index p = 0; p < n; ++p) {
                                    const R x = matrix.block(rdm::Spin::alpha)(p, q);
                                    const R y = matrix.block(rdm::Spin::beta)(p, q);
                                    require(math::abs<R>(x + y) <= allowed,
                                            "spin sum between total spins");
                                    largest = math::max(largest, math::abs<R>(x));
                                }
                            }
                            spin_pairs += largest > R(1) / R(100) ? 1 : 0;
                        }
                        mixed += bra.item.target != ket.item.target &&
                                         bra.columns.columns() != ket.columns.columns()
                                     ? 1
                                     : 0;
                    }
                }
            }
            // RDM-EQ-016 for each root.
            for (Index root = 0; root < bra.columns.columns(); ++root) {
                const auto one =
                    reduced_density<R>(bra_space.value, bra.columns.view().column(root), 1);
                const auto summed = rdm::spin_sum_one(one);
                const auto orbitals = rdm::natural_orbitals<R>(summed.view(), one.labels());
                const Index electrons = base.alpha_electrons + base.beta_electrons;
                const R allowed = rounding<R>(bra.dimension, n, electrons);
                R total(0);
                Index covered = 0;
                for (const auto& entry : orbitals) {
                    const Index m = entry.occupations.size();
                    covered += m;
                    for (Index i = 0; i < m; ++i) {
                        const R occupation = entry.occupations(i);
                        total += occupation;
                        require(i == 0 || occupation <= entry.occupations(i - 1),
                                "decreasing occupations");
                        require(occupation >= -allowed && occupation <= R(2) + allowed,
                                "range of an occupation");
                        for (Index p = 0; p < m; ++p) {
                            R image(0), unit(0);
                            for (Index q = 0; q < m; ++q) {
                                image += summed(entry.orbitals[static_cast<std::size_t>(p)],
                                                entry.orbitals[static_cast<std::size_t>(q)]) *
                                         entry.coefficients(q, i);
                                unit += entry.coefficients(q, i) * entry.coefficients(q, p);
                            }
                            require(math::abs<R>(image - occupation * entry.coefficients(p, i)) <=
                                            allowed &&
                                        math::abs<R>(unit - R(p == i ? 1 : 0)) <= allowed,
                                    "natural orbitals of a solver state");
                        }
                    }
                }
                require(covered == n &&
                            math::abs<R>(total - math::from_integer<R>(electrons)) <= allowed,
                        "sum of the occupations");
                ++natural;
            }
        }
    }
    require(mixed > 20 && spin_pairs > 5 && natural > 20, "number of pairs of solver states");
}

// The analytic cases of the plan that need a CI vector.
template <RealScalar R> void analytic_occupations() {
    const auto active = OrbitalClass::active;
    const R allowed = R(64) * scalar_traits<R>::epsilon();
    const auto near = [&](const R& value, const R& expected) -> bool {
        return math::abs<R>(value - expected) <= allowed;
    };
    // c1 |1 1bar> + c2 |2 2bar> with c = (3/5, 4/5).
    const Space pair(Case{"pair", testing::orbitals_of({active, active}, {0, 1}, {0, 1}), 1, 1,
                          Model::fci, 0, 0});
    const auto patterns = testing::determinants(pair.value);
    linalg::Vector<R> column(2);
    require(patterns.size() == 2, "the pair space");
    for (Index i = 0; i < 2; ++i) {
        column(i) = R(patterns[static_cast<std::size_t>(i)] == 0b0101 ? 3 : 4) / R(5);
    }
    const auto two = reduced_density<R>(pair.value, column.view(), 2);
    const auto one = reduced_density<R>(pair.value, column.view(), 1);
    const auto entries = natural(one);
    const Index upper[]{0, 2}, lower[]{1, 3};
    require(near(two.element(upper, lower), R(12) / R(25)) && entries.size() == 2 &&
                near(entries[0].occupations(0), R(18) / R(25)) &&
                near(entries[1].occupations(0), R(32) / R(25)),
            "occupations of a pair");
    // One excitation from two closed shells, projected on the singlet and the triplet.
    const auto c = OrbitalClass::closed, v = OrbitalClass::virtual_orbital;
    for (const Index twice_spin : {0, 2}) {
        const Space cis(Case{"cis", testing::orbitals_of({c, c, v, v}, {0, 0, 0, 0}, {0}), 2, 2,
                             Model::cis, twice_spin, 0});
        const Tables tables(cis);
        const auto list = testing::determinants(cis.value);
        linalg::Vector<R> excited(cis.value.dimension());
        const Index at = std::ranges::find(list, Pattern{0b00110101}) - list.begin();
        require(at < std::ssize(list), "the excited determinant");
        excited(at) = R(1);
        project_spin<R>(cis.value, {tables.alpha, tables.beta}, twice_spin, excited.view());
        R norm(0);
        for (Index i = 0; i < excited.size(); ++i) {
            norm += excited(i) * excited(i);
        }
        for (Index i = 0; i < excited.size(); ++i) {
            excited(i) /= math::sqrt(norm);
        }
        const auto density = reduced_density<R>(cis.value, excited.view(), 1);
        const auto result = natural(density);
        const int expected[]{2, 1, 1, 0};
        for (Index i = 0; i < 4; ++i) {
            require(near(result.at(0).occupations(i), R(expected[i])),
                    "occupations of one excitation");
        }
    }
}

// One electron, c = (1, i): the occupied natural orbital is c, not its conjugate.
void complex_natural_orbital() {
    const Space space(
        Case{"one", testing::orbitals_of({OrbitalClass::active, OrbitalClass::active}, {0, 0}, {0}),
             1, 0, Model::fci, 1, 0});
    linalg::Vector<Complex> column(2);
    column(0) = Complex(1, 0);
    column(1) = Complex(0, 1);
    const auto one = density_of<Complex>(space.value, column, 1);
    const auto entries = natural(one);
    const Real64 near = 64 * scalar_traits<Binary64>::epsilon();
    require(entries.size() == 1 && math::abs<Binary64>(entries[0].occupations(0) - 2) < near &&
                math::abs<Binary64>(entries[0].occupations(1)) < near,
            "occupations of a complex state");
    for (Index q = 0; q < 2; ++q) {
        for (Index p = 0; p < 2; ++p) {
            const auto& orbital = entries[0].coefficients;
            const Complex projector = orbital(p, 0) * std::conj(orbital(q, 0));
            require(magnitude<Complex>(projector - column(p) * std::conj(column(q)) / Real64(2)) <
                        near,
                    "projector of a complex natural orbital");
        }
    }
}

constexpr rdm::Condition conditions[]{rdm::Condition::p,  rdm::Condition::q,
                                      rdm::Condition::g,  rdm::Condition::t1,
                                      rdm::Condition::t2, rdm::Condition::t2_prime};
constexpr const char* condition_names[]{"p", "q", "g", "t1", "t2", "t2_prime"};

// Small spaces of all models, with and without labels, complete and not.
constexpr std::string_view condition_cases[]{
    "fci-singlet-off:0", "casci-doublet-d2h:1",   "fci-one-electron:1",    "fci-empty:0",
    "fci-one-spin:3",    "fci-filled:0",          "casci-pair:0",          "fci-one-orbital:0",
    "rhf-cis-singlet:0", "rhf-cis-triplet-one:2", "rohf1-cisd-doublet:-1", "cisd-two-electrons:0",
};

std::vector<Case> chosen_cases() {
    std::vector<Case> result;
    for (const Case& item : density_cases()) {
        if (std::ranges::find(condition_cases, item.name) != std::end(condition_cases)) {
            result.push_back(item);
        }
    }
    require(result.size() == std::size(condition_cases), "condition cases");
    return result;
}

// Orders 1 and 2 and the squared norm of an integer state.
template <typename Scalar> struct Densities {
    rdm::DensityMatrix<Scalar> one, two;
    rdm::RealOf<Scalar> norm{0};
    Densities(const CiSpace& space, const linalg::Vector<Scalar>& column)
        : one(density_of<Scalar>(space, column, 1)), two(density_of<Scalar>(space, column, 2)) {
        for (Index i = 0; i < column.size(); ++i) {
            const auto size = magnitude(column(i));
            if constexpr (scalar_traits<Scalar>::is_complex) {
                norm += std::norm(column(i));
            } else {
                norm += size * size;
            }
        }
    }
};

// Every type has the exact matrices of binary64, which the verifier checks, and T2
// is the leading part of T2'.
template <RealScalar R> void condition_matrices() {
    Index borders = 0;
    for (const Case& item : chosen_cases()) {
        const Space space(item);
        const Densities<R> own(space.value, state<R>(space.value.dimension(), 1));
        const Densities<Binary64> reference(space.value,
                                            state<Binary64>(space.value.dimension(), 1));
        for (const auto condition : conditions) {
            for (const auto& block : rdm::condition_blocks(condition, item.orbitals.labels)) {
                auto matrix = rdm::condition_matrix(block, own.one, own.two, own.norm);
                const auto expected =
                    rdm::condition_matrix(block, reference.one, reference.two, reference.norm);
                for (Index j = 0; j < block.dimension; ++j) {
                    for (Index i = 0; i < block.dimension; ++i) {
                        require(matrix(i, j) ==
                                    math::from_integer<R>(static_cast<Index>(expected(i, j))),
                                item.name + ": condition matrix");
                    }
                }
                if (condition != rdm::Condition::t2_prime) {
                    continue;
                }
                const Index inner = block.dimension - block.border;
                rdm::ConditionBlock part = block;
                part.condition = rdm::Condition::t2;
                part.dimension = inner;
                part.border = 0;
                std::optional<R> lowest;
                if (inner > 0) {
                    auto leading = rdm::condition_matrix(part, own.one, own.two, own.norm);
                    for (Index j = 0; j < inner; ++j) {
                        for (Index i = 0; i < inner; ++i) {
                            require(leading(i, j) == matrix(i, j),
                                    item.name + ": T2 is the leading part of T2'");
                        }
                        for (Index i = inner; i < block.dimension; ++i) {
                            borders += matrix(i, j) != R(0) ? 1 : 0;
                        }
                    }
                    lowest = rdm::lowest_eigenvalue<R>(leading.view());
                }
                const auto both = rdm::lowest_t2_eigenvalues<R>(block, matrix.view());
                auto again = rdm::condition_matrix(block, own.one, own.two, own.norm);
                require(both.t2 == lowest &&
                            both.t2_prime == rdm::lowest_eigenvalue<R>(again.view()),
                        item.name + ": eigenvalues of T2 and T2'");
            }
        }
    }
    require(borders > 100, "nonzero borders of T2'");
    // A block of border rows only, which no complete set of rows has.
    linalg::Matrix<R> one(1, 1);
    one(0, 0) = R(3);
    const auto alone =
        rdm::lowest_t2_eigenvalues<R>({rdm::Condition::t2_prime, 1, 0, 0, 1, 1}, one.view());
    require(!alone.t2 && alone.t2_prime == R(3), "a block with border rows only");
    refuses([&] { rdm::lowest_t2_eigenvalues<R>({rdm::Condition::t2, 1, 0, 0, 1, 0}, one.view()); },
            "eigenvalues of T2 from another condition");
    refuses(
        [&] {
            rdm::lowest_t2_eigenvalues<R>({rdm::Condition::t2_prime, 1, 0, 0, 2, 1}, one.view());
        },
        "a matrix of another block");
}

// The rotations lead to spaces of other labels, which need the other groups too.
ReplacementTable all(const StringSpace& strings) {
    std::vector<Index> ids(strings.groups().size());
    std::iota(ids.begin(), ids.end(), Index{0});
    return ReplacementTable(strings, ids);
}

// RDM-EQ-012 with the rotation generators of CI-EQ-008 against the angular
// values that M7 measures on the same roots: two p shells of an atom, or two pi
// pairs on a line. The integrals t_ij t_kl (2 d_ab d_cd + d_ac d_bd + d_ad d_bc)
// between the radial functions i, j, k, l are invariant under rotations.
template <RealScalar R> void angular_momentum(bool atom) {
    const Index shell = atom ? 3 : 2, n = 2 * shell;
    AngularRoute<R> route;
    route.atomic = route.inversion = atom;
    route.coordinate_codes =
        atom ? std::array<LabelCode, 3>{4, 2, 1} : std::array<LabelCode, 3>{2, 1, 0};
    route.omega = R(atom ? 2 : 1);
    route.tolerance = R(8) * math::sqrt(scalar_traits<R>::epsilon()) * route.omega;
    route.allowance = R(32 * n) * scalar_traits<R>::epsilon();
    for (std::size_t axis = atom ? 0 : 2; axis < 3; ++axis) {
        const std::size_t u = (axis + 1) % 3, w = (axis + 2) % 3;
        RotationGenerator<R> generator{
            axis, LabelCode(route.coordinate_codes[u] ^ route.coordinate_codes[w]),
            linalg::Matrix<R>(n, n)};
        for (Index first = 0; first < n; first += shell) {
            const Index i = first + static_cast<Index>(u), j = first + static_cast<Index>(w);
            generator.matrix(j, i) = R(1);
            generator.matrix(i, j) = R(-1);
        }
        route.generators.push_back(std::move(generator));
    }
    ActiveOrbitals orbitals;
    for (LabelCode code = 0; code < (atom ? 8 : 4); ++code) {
        orbitals.label_order.push_back(code);
    }
    for (Index p = 0; p < n; ++p) {
        orbitals.classes.push_back(OrbitalClass::active);
        orbitals.labels.push_back(route.coordinate_codes[static_cast<std::size_t>(p % shell)]);
    }
    const auto radial = [&](Index p, Index q) -> Index { return p / shell == q / shell ? 2 : 1; };
    const auto same = [&](Index p, Index q) { return p % shell == q % shell ? 1 : 0; };
    linalg::Vector<R> unique(rdm::triangle_length(rdm::triangle_length(n)));
    Index place = 0;
    for (Index p = 0; p < n; ++p) {
        for (Index q = 0; q <= p; ++q) {
            for (Index r = 0; r <= p; ++r) {
                for (Index s = 0; s <= (r == p ? q : r); ++s) {
                    unique(place++) = R(radial(p, q) * radial(r, s) *
                                        (2 * same(p, q) * same(r, s) + same(p, r) * same(q, s) +
                                         same(p, s) * same(q, r))) /
                                      R(8);
                }
            }
        }
    }
    const DenseTwoElectron<R> source(n, unique.view());
    ActiveHamiltonian<R> hamiltonian{R(0), linalg::Matrix<R>(n, n), source};
    for (Index p = 0; p < n; ++p) {
        hamiltonian.one_body(p, p) = R(p / shell);
    }
    const Index first = atom ? 2 : 2, second = 1;
    const StringSpace alpha(orbitals, first), beta(orbitals, second);
    std::map<Index, Index> numbers;
    for (const LabelCode label : orbitals.label_order) {
        const CiSpace space(alpha, beta, Model::fci, 1, label);
        const Index available = space.dimension() == 0 ? 0 : count_states(space, 1).spin_states;
        if (available == 0) {
            continue;
        }
        const ReplacementTable a = all(alpha), b = all(beta);
        const auto solved = solve_block<R>(space, {a, b}, hamiltonian,
                                           {Solver::dense, std::min<Index>(available, 4)}, &route);
        for (Index root = 0; root < solved.roots.vectors.columns(); ++root) {
            const auto column = solved.roots.vectors.view().column(root);
            const auto bar_one = rdm::spin_sum_one(reduced_density<R>(space, column, 1));
            const auto bar_two = rdm::spin_sum_two(reduced_density<R>(space, column, 2));
            R value(0);
            for (const auto& generator : route.generators) {
                const auto& g = generator.matrix;
                for (Index p = 0; p < n; ++p) {
                    for (Index q = 0; q < n; ++q) {
                        if (g(p, q) == R(0)) {
                            continue;
                        }
                        for (Index s = 0; s < n; ++s) {
                            value += g(p, q) * g(p, s) * bar_one(q, s);
                            for (Index r = 0; r < n; ++r) {
                                value += g(p, q) * g(r, s) * bar_two(q, r, p, s);
                            }
                        }
                    }
                }
            }
            const auto& angular = solved.angular.at(static_cast<std::size_t>(root));
            require(math::abs<R>(value - angular.value) <=
                        rounding<R>(space.dimension(), n, (first + second) * (first + second)),
                    "angular momentum of a root");
            if (angular.quantum_number) {
                ++numbers[*angular.quantum_number];
            }
        }
    }
    // S, P and D of the atom, Pi and Phi on the line.
    const auto expected = atom ? std::map<Index, Index>{{0, 1}, {1, 6}, {2, 9}}
                               : std::map<Index, Index>{{1, 6}, {3, 2}};
    require(numbers == expected, "number of roots of each angular momentum");
}

// The minor of a matrix over spin orbitals with the given rows and columns.
template <typename Scalar>
Scalar minor(const linalg::Matrix<Scalar>& matrix, std::span<const Index> rows,
             std::span<const Index> columns) {
    if (rows.empty()) {
        return Scalar(1);
    }
    Scalar total(0);
    std::vector<Index> rest(columns.begin() + 1, columns.end());
    for (std::size_t j = 0; j < columns.size(); ++j) {
        if (j > 0) {
            rest[j - 1] = columns[j - 1];
        }
        const Scalar entry = matrix(rows[0], columns[j]);
        if (entry != Scalar(0)) {
            const Scalar term = entry * minor<Scalar>(matrix, rows.subspan(1), rest);
            total += j % 2 == 0 ? term : Scalar(-term);
        }
    }
    return total;
}

std::vector<std::vector<Index>> increasing(Index modes, Index size) {
    std::vector<std::vector<Index>> result;
    for (Pattern pattern = 0; pattern < Pattern{1} << modes; ++pattern) {
        if (std::popcount(pattern) == size) {
            auto& tuple = result.emplace_back();
            for (Index p = 0; p < modes; ++p) {
                if ((pattern >> p & 1) != 0) {
                    tuple.push_back(p);
                }
            }
        }
    }
    return result;
}

// Orbitals phi'_p = sum_q V_qp phi_q of a full space, with an integer V and
// V^+ V = m 1, so V / sqrt(m) is unitary. The coefficients transform with the
// N-rowed minors and the matrices of order k with the k-rowed ones. The factors of
// sqrt(m) are even powers and everything stays an integer: with c' from V,
//   m^k Gamma'^P_Q = m^N sum_RS M_RP conj(M_SQ) Gamma^R_S.
template <typename Scalar> void rotation(Index alpha_electrons, Index beta_electrons) {
    constexpr Index n = 4;
    const auto quaternion = [&](int a, int b, int c, int d) {
        const int entries[4][4]{{a, -b, -c, -d}, {b, a, -d, c}, {c, d, a, -b}, {d, -c, b, a}};
        linalg::Matrix<Scalar> matrix(n, n);
        for (Index j = 0; j < n; ++j) {
            for (Index i = 0; i < n; ++i) {
                matrix(i, j) = Scalar(entries[i][j]);
            }
        }
        return matrix;
    };
    Real64 m = 6;
    linalg::Matrix<Scalar> v = quaternion(1, 2, 1, 0);
    if constexpr (scalar_traits<Scalar>::is_complex) {
        // Q D Q' with the phases D = diag(1, i, -1, i).
        const auto left = quaternion(1, 1, 0, 0), right = quaternion(1, 0, 1, 1);
        const Scalar phases[]{Scalar(1), Scalar(0, 1), Scalar(-1), Scalar(0, 1)};
        for (Index j = 0; j < n; ++j) {
            for (Index i = 0; i < n; ++i) {
                v(i, j) = Scalar(0);
                for (Index k = 0; k < n; ++k) {
                    v(i, j) += left(i, k) * phases[k] * right(k, j);
                }
            }
        }
    }
    linalg::Matrix<Scalar> modes(2 * n, 2 * n);
    for (Index j = 0; j < n; ++j) {
        for (Index i = 0; i < n; ++i) {
            modes(i, j) = modes(n + i, n + j) = v(i, j);
            Scalar entry(0);
            for (Index k = 0; k < n; ++k) {
                entry += conjugate(v(k, i)) * v(k, j);
            }
            require(entry == Scalar(i == j ? m : 0), "a scaled unitary matrix");
        }
    }
    const Space space(Case{
        "rotation",
        testing::orbitals_of(std::vector<OrbitalClass>(4, OrbitalClass::active), {0, 0, 0, 0}, {0}),
        alpha_electrons, beta_electrons, Model::fci, alpha_electrons - beta_electrons, 0});
    const Index d = space.value.dimension(), electrons = alpha_electrons + beta_electrons;
    const auto column = state<Scalar>(d, 3);
    const auto patterns = testing::determinants(space.value);
    const auto tuple_of = [](Pattern pattern) {
        std::vector<Index> tuple;
        for (Index p = 0; p < 2 * n; ++p) {
            if ((pattern >> p & 1) != 0) {
                tuple.push_back(p);
            }
        }
        return tuple;
    };
    linalg::Vector<Scalar> rotated(d);
    for (Index j = 0; j < d; ++j) {
        const auto to = tuple_of(patterns[static_cast<std::size_t>(j)]);
        for (Index i = 0; i < d; ++i) {
            const auto from = tuple_of(patterns[static_cast<std::size_t>(i)]);
            rotated(j) += conjugate(minor<Scalar>(modes, from, to)) * column(i);
        }
    }
    const auto power = [&](Index exponent) {
        Real64 result = 1;
        for (Index i = 0; i < exponent; ++i) {
            result *= m;
        }
        return result;
    };
    for (Index order = 1; order <= rdm::maximum_order; ++order) {
        const auto before = density_of<Scalar>(space.value, column, order);
        const auto after = density_of<Scalar>(space.value, rotated, order);
        const std::vector<std::vector<Index>> tuples = increasing(2 * n, order);
        const Index count = std::ssize(tuples);
        linalg::Matrix<Scalar> minors(count, count), half(count, count);
        const auto at = [&](Index i) -> const std::vector<Index>& {
            return tuples[static_cast<std::size_t>(i)];
        };
        for (Index j = 0; j < count; ++j) {
            for (Index i = 0; i < count; ++i) {
                minors(i, j) = minor<Scalar>(modes, at(i), at(j));
            }
        }
        for (Index q = 0; q < count; ++q) {
            for (Index r = 0; r < count; ++r) {
                for (Index s = 0; s < count; ++s) {
                    if (minors(s, q) != Scalar(0)) {
                        half(r, q) += conjugate(minors(s, q)) * before.element(at(r), at(s));
                    }
                }
            }
        }
        for (Index q = 0; q < count; ++q) {
            for (Index p = 0; p < count; ++p) {
                Scalar total(0);
                for (Index r = 0; r < count; ++r) {
                    total += minors(r, p) * half(r, q);
                }
                require(Scalar(power(order)) * after.element(at(p), at(q)) ==
                            Scalar(power(electrons)) * total,
                        "covariance of a density matrix");
            }
        }
    }
    // Eigenvalues of both states, the rotated one divided by m^N.
    const Densities<Scalar> before(space.value, column), after(space.value, rotated);
    const Real64 factor = power(electrons), epsilon = scalar_traits<Binary64>::epsilon();
    require(after.norm == factor * before.norm, "norm of the rotated state");
    const std::vector<LabelCode> labels(4, 0);
    const auto old_orbitals = natural(before.one);
    const auto new_orbitals = natural(after.one);
    for (Index i = 0; i < n; ++i) {
        require(math::abs<Binary64>(new_orbitals[0].occupations(i) / factor -
                                    old_orbitals[0].occupations(i)) <= 256 * epsilon * before.norm,
                "natural occupations of the rotated state");
    }
    for (const auto condition : conditions) {
        for (const auto& block : rdm::condition_blocks(condition, labels)) {
            auto first = rdm::condition_matrix(block, before.one, before.two, before.norm);
            auto second = rdm::condition_matrix(block, after.one, after.two, after.norm);
            Real64 square = 0;
            for (Index j = 0; j < block.dimension; ++j) {
                for (Index i = 0; i < block.dimension; ++i) {
                    square += std::norm(first(i, j));
                }
            }
            const auto x = rdm::lowest_eigenvalue<Scalar>(first.view());
            const auto y = rdm::lowest_eigenvalue<Scalar>(second.view());
            require(math::abs<Binary64>(*y / factor - *x) <=
                        64 * epsilon * math::from_integer<Binary64>(block.dimension) *
                            math::sqrt(square),
                    "eigenvalues of the rotated state");
        }
    }
    // The energy with rotated integrals, both terms scaled by m^2.
    if constexpr (!scalar_traits<Scalar>::is_complex) {
        std::mt19937_64 engine(17);
        const auto draw = [&]() -> Real64 {
            return math::from_integer<Binary64>(static_cast<Index>(engine() >> 20) % 5 - 2);
        };
        linalg::Matrix<Binary64> one(n, n), new_one(n, n);
        for (Index q = 0; q < n; ++q) {
            for (Index p = 0; p <= q; ++p) {
                one(p, q) = one(q, p) = draw();
            }
        }
        const Index pair_count = rdm::triangle_length(n);
        linalg::Vector<Binary64> unique(rdm::triangle_length(pair_count)),
            new_unique(unique.size());
        for (Index i = 0; i < unique.size(); ++i) {
            unique(i) = draw();
        }
        const DenseTwoElectron<Binary64> two(n, unique.view());
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q < n; ++q) {
                for (Index r = 0; r < n; ++r) {
                    for (Index s = 0; s < n; ++s) {
                        new_one(p, q) += m * v(r, p) * v(s, q) * one(r, s);
                    }
                }
            }
        }
        Index place = 0;
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q <= p; ++q) {
                for (Index r = 0; r <= p; ++r) {
                    for (Index s = 0; s <= (r == p ? q : r); ++s) {
                        Real64 value = 0;
                        for (Index t = 0; t < n; ++t) {
                            for (Index u = 0; u < n; ++u) {
                                for (Index w = 0; w < n; ++w) {
                                    for (Index x = 0; x < n; ++x) {
                                        value += v(t, p) * v(u, q) * v(w, r) * v(x, s) *
                                                 two.value(t, u, w, x);
                                    }
                                }
                            }
                        }
                        new_unique(place++) = value;
                    }
                }
            }
        }
        const DenseTwoElectron<Binary64> new_two(n, new_unique.view());
        const auto energy = [](const Densities<Binary64>& densities,
                               const linalg::Matrix<Binary64>& core,
                               const DenseTwoElectron<Binary64>& source) {
            const auto summed = rdm::spin_sum_one(densities.one);
            return rdm::energy<Binary64>(
                0, core.view(),
                [&](Index p, Index q, Index r, Index s) { return source.value(p, q, r, s); },
                summed.view(), rdm::spin_sum_two(densities.two), 1);
        };
        const Tables tables(space);
        const ActiveHamiltonian<Binary64> hamiltonian{0, new_one.clone(), new_two};
        linalg::Vector<Binary64> image(d);
        apply_hamiltonian<Binary64>(space.value, {tables.alpha, tables.beta}, hamiltonian,
                                    rotated.view(), image.view());
        Real64 direct = 0;
        for (Index i = 0; i < d; ++i) {
            direct += rotated(i) * image(i);
        }
        const Real64 original = energy(before, one, two), final = energy(after, new_one, new_two);
        require(original != 0 && final == power(electrons + 2) * original && final == direct,
                "energy with rotated integrals");
    }
}

// Refuses a fraction instead of cutting it off.
Index exact_integer(Real64 component) {
    require(math::is_finite(component) &&
                math::abs(component) < math::from_integer<Binary64>(Index{1} << 50),
            "a dumped component is not finite or out of range");
    const Index integer = static_cast<Index>(component);
    require(math::from_integer<Binary64>(integer) == component,
            "a dumped component is not an integer");
    return integer;
}

template <typename Scalar> void print(const Scalar& value) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        std::cout << ' ' << exact_integer(value.real()) << ' ' << exact_integer(value.imag())
                  << '\n';
    } else {
        std::cout << ' ' << exact_integer(value) << " 0\n";
    }
}

template <typename Scalar>
void print_state(const char* word, const CiSpace& space, const linalg::Vector<Scalar>& column) {
    const auto patterns = testing::determinants(space);
    for (Index i = 0; i < column.size(); ++i) {
        std::cout << word << ' ' << patterns[static_cast<std::size_t>(i)];
        print(column(i));
    }
}

// The lowest eigenvalue as computed in type R, with all its digits.
template <RealScalar R>
void print_lowest(const char* type, const Case& item, const Densities<R>& densities,
                  const rdm::ConditionBlock& block) {
    auto matrix = rdm::condition_matrix(block, densities.one, densities.two, densities.norm);
    const auto lowest = rdm::lowest_eigenvalue<R>(matrix.view());
    require(lowest && math::is_finite(*lowest), item.name + ": a lowest eigenvalue");
    std::cout << "lowest " << type << ' ' << format_decimal(*lowest) << '\n';
}

template <typename Scalar> void dump_states() {
    const char* const kind = scalar_traits<Scalar>::is_complex ? "complex" : "real";
    for (const Pair& pair : pairs()) {
        const Space bra_space(pair.bra), ket_space(pair.ket);
        const auto bra = state<Scalar>(bra_space.value.dimension(), 1);
        const auto ket = state<Scalar>(ket_space.value.dimension(), 2);
        const Index n = bra_space.alpha.orbital_count();
        std::cout << "pair " << pair.name << '/' << kind << ' ' << n << '\n';
        print_state("bra", bra_space.value, bra);
        print_state("ket", ket_space.value, ket);
        const auto matrix = transition_of<Scalar>(bra_space.value, bra, ket_space.value, ket);
        for (Index p = 0; p < 2 * n; ++p) {
            for (Index q = 0; q < 2 * n; ++q) {
                if (matrix.element(p, q) != Scalar(0)) {
                    std::cout << "transition " << p << ' ' << q;
                    print(matrix.element(p, q));
                }
            }
        }
    }
    for (const Case& item : chosen_cases()) {
        const Space space(item);
        const auto column = state<Scalar>(space.value.dimension(), 1);
        std::cout << "state " << item.name << '/' << kind << ' ' << space.alpha.orbital_count();
        for (const LabelCode label : item.orbitals.labels) {
            std::cout << ' ' << label;
        }
        std::cout << '\n';
        print_state("bra", space.value, column);
        const Densities<Scalar> densities(space.value, column);
        const Index d = space.value.dimension();
        [[maybe_unused]] const Densities<Binary32> in_binary32(space.value, state<Binary32>(d, 1));
        [[maybe_unused]] const Densities<Binary64> in_binary64(space.value, state<Binary64>(d, 1));
#if defined(MAHOQC_ENABLE_BINARY128)
        [[maybe_unused]] const Densities<Binary128> in_binary128(space.value,
                                                                 state<Binary128>(d, 1));
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        [[maybe_unused]] const Densities<MultiPrecision> in_mpfr(space.value,
                                                                 state<MultiPrecision>(d, 1));
#endif
        for (std::size_t c = 0; c < std::size(conditions); ++c) {
            for (const auto& block : rdm::condition_blocks(conditions[c], item.orbitals.labels)) {
                std::cout << "condition " << condition_names[c] << ' ' << block.removed_alpha << ' '
                          << block.removed_beta << ' ' << block.label << ' ' << block.dimension
                          << ' ' << block.border << '\n';
                auto matrix =
                    rdm::condition_matrix(block, densities.one, densities.two, densities.norm);
                for (Index j = 0; j < block.dimension; ++j) {
                    for (Index i = 0; i < block.dimension; ++i) {
                        if (matrix(i, j) != Scalar(0)) {
                            std::cout << "element " << i << ' ' << j;
                            print(matrix(i, j));
                        }
                    }
                }
                if constexpr (scalar_traits<Scalar>::is_complex) {
                    std::cout << "lowest binary64 "
                              << format_decimal(*rdm::lowest_eigenvalue<Scalar>(matrix.view()))
                              << '\n';
                } else {
                    print_lowest<Binary32>("binary32", item, in_binary32, block);
                    print_lowest<Binary64>("binary64", item, in_binary64, block);
#if defined(MAHOQC_ENABLE_BINARY128)
                    print_lowest<Binary128>("binary128", item, in_binary128, block);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
                    print_lowest<MultiPrecision>("mpfr", item, in_mpfr, block);
#endif
                }
            }
        }
    }
}

// The number of decisive regimes and the cap of T1, T2 and T2'.
template <RealScalar R> inline constexpr int trace_regimes = std::is_same_v<R, Binary32> ? 0 : 4;
template <RealScalar R> inline constexpr int condition_regimes = 4;
template <RealScalar R> R condition_cap() { return R(1) / R(1 << 15); }

// The frozen rules of the two checks calibrated in part D, below, at and above every
// bound (docs/verification/rdm.md, "Calibration of transitions and three-index
// conditions: results").
template <RealScalar R> void new_limits() {
    using rdm::RoundingCheck;
    constexpr bool single = std::is_same_v<R, Binary32>;
    constexpr bool common = single || std::is_same_v<R, Binary64>;
    const Index largest = common ? 1460 : (scalar_traits<R>::precision() < 200 ? 744 : 497);
    const auto trace = [](Index d, Index n, rdm::Electrons electrons, Index order = 1) {
        return rdm::rounding_limit<R>(RoundingCheck::transition_trace, order, d, n, electrons);
    };
    const auto lowest = [](Index d, Index n, Index dimension, const R& scale = R(1),
                           Index order = 2) {
        return rdm::rounding_limit<R>(RoundingCheck::three_index_eigenvalue, order, d, n, {1, 1},
                                      scale, dimension);
    };
    const R unit = R(32) * scalar_traits<R>::epsilon();
    const auto close = [](const std::optional<R>& limit, const R& expected) -> bool {
        return limit &&
               math::abs<R>(*limit - expected) <= R(16) * scalar_traits<R>::epsilon() * expected;
    };
    // Ten orbitals: the regimes end at 400, 3600, 67600 and 1440000 determinants.
    const Index bounds[]{400, 3600, 67600, 1440000};
    for (int regime = 0; regime < 4; ++regime) {
        for (const Index step : {-1, 0, 1}) {
            const Index d = bounds[regime] + step;
            const R size = R(10) * math::sqrt(math::from_integer<R>(d));
            const int own = regime + (step > 0 ? 1 : 0);
            const auto pair = trace(d, 10, {3, 2});
            require(pair.has_value() == (own < trace_regimes<R>),
                    "regimes of the transition trace");
            require(!pair || close(pair, unit * size * R(5)), "limit of the transition trace");
            const auto value = lowest(d, 10, 100);
            require(value.has_value() == (own < condition_regimes<R>), "regimes of T1, T2 and T2'");
            require(!value ||
                        close(value, math::min(R(unit * (size + R(100))), condition_cap<R>())),
                    "limit of T1, T2 and T2'");
        }
    }
    for (const Index order : {2, 3, 4}) {
        require(!trace(36, 4, {2, 2}, order), "a transition has order 1 only");
    }
    for (const Index order : {1, 3, 4}) {
        require(!lowest(36, 4, 10, R(1), order), "T1, T2 and T2' use order 2");
    }
    require(lowest(36, 4, largest - 1) && lowest(36, 4, largest) && !lowest(36, 4, largest + 1),
            "largest dimension of T1, T2 and T2'");
    // The other conditions keep their own bound.
    const auto other = [](Index dimension) {
        return rdm::rounding_limit<R>(RoundingCheck::eigenvalue, 2, 36, 4, {2, 2}, R(1), dimension)
            .has_value();
    };
    require(other(1152) && !other(1153), "largest dimension of the other conditions");
    // No electron counts as one; a scale below one counts as one.
    require(trace(36, 4, {0, 0}) == trace(36, 4, {1, 0}), "a transition without electrons");
    const auto one = lowest(36, 4, 10);
    require(one && lowest(36, 4, 10, R(0)) == one && lowest(36, 4, 10, R(1) / R(2)) == one &&
                lowest(36, 4, 10, R(4)) == R(*one * R(4)),
            "scale of T1, T2 and T2'");
    if constexpr (std::is_same_v<R, Binary64>) {
        // The cap is reached only by far more orbitals than determinants.
        require(trace(1, 12000, {12000, 12000}) == R(1) / R(1 << 22) &&
                    close(trace(1, 1000, {1000, 1000}), unit * 1000 * 2000) &&
                    !trace(1, 12001, {1, 1}),
                "cap of the transition trace");
    }
    refuses([&] { trace(0, 4, {2, 2}); }, "no determinant");
    refuses([&] { trace(36, 4, {5, 2}); }, "more electrons than orbitals");
    refuses([&] { lowest(36, 4, 10, R(-1)); }, "negative scale");
    refuses([&] { lowest(36, 4, 10, R(1) / R(0)); }, "infinite scale");
    refuses([&] { lowest(36, 4, -1); }, "negative dimension");

    // For a pair of spaces the larger number of determinants counts.
    const auto list = density_cases();
    Index unequal = 0;
    for (const Case& item : list) {
        for (const LabelCode label : item.orbitals.label_order) {
            Case other_item = item;
            other_item.target = label;
            const Space bra(item), ket(other_item);
            const Index d = bra.value.dimension(), e = ket.value.dimension();
            const auto limit = transition_trace_limit<R>(bra.value, ket.value);
            require(limit == transition_trace_limit<R>(ket.value, bra.value) &&
                        limit == trace(std::max(d, e), bra.alpha.orbital_count(),
                                       {item.alpha_electrons, item.beta_electrons}),
                    item.name + ": limit of a pair");
            unequal += d != e ? 1 : 0;
        }
    }
    require(unequal > 10, "pairs with unequal numbers of determinants");
}

template <RealScalar R> void run(const char* type) {
    try {
        new_limits<R>();
        exact_transitions<R>();
        solved_pairs<R>();
        analytic_occupations<R>();
        condition_matrices<R>();
        angular_momentum<R>(true);
        angular_momentum<R>(false);
    } catch (const std::exception& error) {
        throw std::runtime_error(std::string(type) + ", " + error.what());
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        const std::string_view mode = argc == 2 ? argv[1] : "";
        if (mode == "--dump") {
            dump_states<Binary64>();
            dump_states<Complex>();
            std::cout << "end\n";
            return 0;
        }
        if (mode == "mpfr") {
#if defined(MAHOQC_ENABLE_MPFR)
            run<MultiPrecision>("mpfr");
            return 0;
#else
            throw std::runtime_error("MPFR is not enabled in this build");
#endif
        }
        require(argc == 1, "usage: test_ci_states [mpfr | --dump]");
        refusals();
        library_boundaries();
        opposite_parity();
        exact_transitions<Complex>();
        complex_natural_orbital();
        for (const auto& [alpha, beta] : {std::pair<Index, Index>{2, 1}, {2, 2}, {3, 1}}) {
            rotation<Binary64>(alpha, beta);
            rotation<Complex>(alpha, beta);
        }
        run<Binary32>("binary32");
        run<Binary64>("binary64");
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>("binary128");
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}

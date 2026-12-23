// M8 part B: density matrices of CI vectors (docs/verification/rdm.md).
// Usage: test_ci_density [mpfr | --dump]. The dump is checked by
// tools/reference/rdm-oracle.py --ci.
#include "cases.hpp"
#include "density_kernel.hpp"
#include "density_reference.hpp"

#include "mahoqc/ci/solver.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/rdm/conditions.hpp"
#include "mahoqc/rdm/derived.hpp"
#include "mahoqc/rdm/limits.hpp"

#include <array>
#include <complex>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using testing::Case;
using Complex = std::complex<Binary64>;

void require(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename Action> void refuses(ErrorKind kind, Action action, const char* what) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == kind, std::string("wrong error kind: ") + what);
        return;
    }
    throw std::runtime_error(std::string("missing refusal: ") + what);
}

// The cases of M7 with every projection |M_S| <= S, and electron counts the
// M7 list lacks: one spin exhausted with a full other one, a filled space.
std::vector<Case> cases() {
    std::vector<Case> result;
    auto base = testing::cases();
    const auto a = OrbitalClass::active;
    base.push_back({"fci-one-spin", testing::orbitals_of({a, a, a}, {0, 1, 2}, {0, 1, 2, 3}), 3, 0,
                    Model::fci, 3, 3});
    base.push_back(
        {"fci-filled", testing::orbitals_of({a, a}, {0, 1}, {0, 1}), 2, 2, Model::fci, 0, 0});
    base.push_back(
        {"casci-pair", testing::orbitals_of({a, a}, {0, 1}, {0, 1}), 1, 1, Model::casci, 2, 1});
    for (const Case& item : base) {
        const Index n = std::ssize(item.orbitals.classes);
        const Index electrons = item.alpha_electrons + item.beta_electrons;
        for (Index m = item.twice_spin; m >= -item.twice_spin; m -= 2) {
            Case next = item;
            next.alpha_electrons = (electrons + m) / 2;
            next.beta_electrons = (electrons - m) / 2;
            if (next.alpha_electrons > n || next.beta_electrons > n || next.beta_electrons < 0 ||
                next.alpha_electrons < 0) {
                continue;
            }
            next.name += ":" + std::to_string(m);
            result.push_back(next);
        }
    }
    return result;
}

struct Space {
    StringSpace alpha, beta;
    CiSpace value;
    explicit Space(const Case& item)
        : alpha(item.orbitals, item.alpha_electrons), beta(item.orbitals, item.beta_electrons),
          value(alpha, beta, item.model, item.twice_spin, item.target) {}
    Space(const Space&) = delete;
    Space& operator=(const Space&) = delete;
};

// Coefficients from -2, -1, 1 and 2 for both parts.
std::vector<Index> integers(Index count, std::uint64_t seed) {
    std::mt19937_64 engine(seed);
    std::vector<Index> result;
    for (Index i = 0; i < count; ++i) {
        const auto bits = engine() >> 20;
        result.push_back(((bits & 1) != 0 ? 1 : 2) * ((bits & 2) != 0 ? 1 : -1));
    }
    return result;
}

template <typename Scalar> linalg::Vector<Scalar> convert(const std::vector<Index>& values) {
    linalg::Vector<Scalar> result(std::ssize(values));
    for (Index i = 0; i < result.size(); ++i) {
        result(i) = math::from_integer<Scalar>(values[static_cast<std::size_t>(i)]);
    }
    return result;
}

const ci::detail::DensityLimits small_limits[]{{1, 1}, {3, 2}, {2, 5}, {7, 1000}};

// Every type and every chunk and tile size give the same integers as the
// determinant-wise reference.
template <RealScalar R> void exact_checks() {
    Index checked = 0;
    for (const Case& item : cases()) {
        const Space space(item);
        const auto values = integers(space.value.dimension(), 7);
        const auto patterns = testing::determinants(space.value);
        const auto column = convert<R>(values);
        for (Index order = 1; order <= 2; ++order) {
            const auto density = reduced_density<R>(space.value, column.view(), order);
            require(density.order() == order &&
                        density.electrons() ==
                            rdm::Electrons{item.alpha_electrons, item.beta_electrons} &&
                        std::ranges::equal(density.labels(), item.orbitals.labels),
                    item.name + ": description");
            for (Index k = 0; k <= order; ++k) {
                const auto expected =
                    testing::reference_block<Index>(patterns, values, item.orbitals, order, k);
                const auto block = density.block(k);
                require(block.size() == std::ssize(expected), item.name + ": block length");
                for (Index i = 0; i < block.size(); ++i) {
                    require(block(i) ==
                                math::from_integer<R>(expected[static_cast<std::size_t>(i)]),
                            item.name + ": element");
                }
            }
            for (const auto& limits : small_limits) {
                const auto other =
                    ci::detail::build_density<R>(space.value, column.view(), order, limits);
                for (Index i = 0; i < density.values().size(); ++i) {
                    require(other.values()(i) == density.values()(i),
                            item.name + ": chunk or tile boundary");
                }
            }
        }
        // The same state in the space without labels.
        Case off = item;
        off.orbitals.labels.assign(item.orbitals.labels.size(), 0);
        off.orbitals.label_order = {0};
        off.target = 0;
        const Space all(off);
        std::vector<Index> spread;
        for (const auto pattern : testing::determinants(all.value)) {
            const auto found = std::find(patterns.begin(), patterns.end(), pattern);
            spread.push_back(
                found == patterns.end()
                    ? 0
                    : values[static_cast<std::size_t>(std::distance(patterns.begin(), found))]);
        }
        const auto long_column = convert<R>(spread);
        for (Index order = 1; order <= 2; ++order) {
            const auto with = reduced_density<R>(space.value, column.view(), order);
            const auto without = reduced_density<R>(all.value, long_column.view(), order);
            for (Index i = 0; i < with.values().size(); ++i) {
                require(with.values()(i) == without.values()(i), item.name + ": labels off");
            }
        }
        ++checked;
    }
    require(checked > 50, "number of cases");
}

// More than one chunk and more than one tile of the library's own sizes.
void library_boundaries() {
    using enum OrbitalClass;
    ActiveOrbitals orbitals{
        std::vector<OrbitalClass>(17, active), std::vector<LabelCode>(17, 0), {0}};
    const StringSpace alpha(orbitals, 1), beta(orbitals, 5);
    const CiSpace space(alpha, beta, Model::fci, 4, 0);
    const auto steps = density_steps(17, {1, 5}, 2);
    require(steps.size() == 2 && steps[1].chunk == density_chunk_rows * 289 &&
                steps[1].tile == density_tile_columns * density_tile_columns,
            "a case beyond one chunk and one tile");
    const auto all = testing::determinants(space);
    std::vector<Index> values(all.size(), 0);
    std::vector<testing::Pattern> patterns;
    std::vector<Index> kept;
    std::mt19937_64 engine(11);
    for (std::size_t i = 0; i < all.size(); ++i) {
        if (engine() % 128 == 0 || i + 60 > all.size()) {
            values[i] = (engine() & 4096) != 0 ? 1 : -2;
            patterns.push_back(all[i]);
            kept.push_back(values[i]);
        }
    }
    const auto column = convert<Binary64>(values);
    const auto density = reduced_density<Binary64>(space, column.view(), 2);
    for (Index k = 0; k <= 2; ++k) {
        const auto expected = testing::reference_block<Index>(patterns, kept, orbitals, 2, k);
        for (Index i = 0; i < density.block(k).size(); ++i) {
            require(density.block(k)(i) ==
                        math::from_integer<Binary64>(expected[static_cast<std::size_t>(i)]),
                    "element beyond one chunk or tile");
        }
    }
}

void size_checks() {
    // n = 5, (3, 2): the counts of docs/design/rdm.md, "Memory".
    const auto steps = density_steps(5, {3, 2}, 2);
    require(steps.size() == 3, "number of steps");
    // k_alpha = 0: rows C(5,0) = 1, columns C(2,0) C(5,2) = 10.
    require(steps[0].k_alpha == 0 && steps[0].remaining == rdm::Electrons{3, 0} &&
                steps[0].chunk == 10 && steps[0].tile == 100 && steps[0].indices == 45,
            "step 0");
    // k_alpha = 1: rows C(5,1) = 5, columns C(3,1) C(5,1) = 15.
    require(steps[1].remaining == rdm::Electrons{2, 1} && steps[1].chunk == 75 &&
                steps[1].tile == 225 && steps[1].indices == 25 + 6 + 45 + 3,
            "step 1");
    // k_alpha = 2: rows C(5,2) = 10, columns C(4,2) = 6.
    require(steps[2].remaining == rdm::Electrons{1, 2} && steps[2].chunk == 60 &&
                steps[2].tile == 36 && steps[2].indices == 10 + 12 + 18 + 3,
            "step 2");
    require(density_steps(4, {1, 0}, 2).empty() && density_steps(0, {0, 0}, 1).empty(),
            "steps without electrons");
    require(density_steps(6, {3, 3}, 4).size() == 3, "order 4");
    const auto wrong = ErrorKind::internal_error;
    refuses(wrong, [] { density_steps(4, {1, 1}, 0); }, "order 0");
    refuses(wrong, [] { density_steps(4, {1, 1}, 5); }, "order 5");
    refuses(wrong, [] { density_steps(4, {5, 1}, 1); }, "too many electrons");
    refuses(wrong, [] { density_steps(4, {1, -1}, 1); }, "negative electrons");
    refuses(wrong, [] { density_steps(-1, {0, 0}, 1); }, "negative orbitals");
    const auto large = ErrorKind::unsupported;
    refuses(large, [] { density_steps(200, {1, 100}, 1); }, "row count");
    refuses(large, [] { density_steps(Index{1} << 40, {1, 1}, 2); }, "column count");
    refuses(large, [] { density_steps(66, {1, 34}, 2); }, "index map");
    const auto list = testing::cases();
    const Space space(list.front());
    const linalg::Vector<Binary64> column(space.value.dimension());
    const linalg::Vector<Binary64> shorter(space.value.dimension() - 1);
    for (const Index order : {0, 3, 4}) {
        refuses(
            wrong, [&] { reduced_density<Binary64>(space.value, column.view(), order); },
            "order of a density matrix");
    }
    refuses(
        wrong, [&] { reduced_density<Binary64>(space.value, shorter.view(), 1); }, "column length");
}

// The roots of the M7 solver: every check passes or is not decisive.
template <RealScalar R> void solved_states() {
    Index states = 0;
    for (const Case& item : cases()) {
        const Space space(item);
        const Index available = count_states(space.value, item.twice_spin).spin_states;
        if (available == 0) {
            continue;
        }
        const ReplacementTable a(space.alpha, space.value.alpha_groups()),
            b(space.beta, space.value.beta_groups());
        const Replacements tables{a, b};
        const testing::TestHamiltonian<R> hamiltonian(item.orbitals);
        SolverOptions<R> options;
        options.roots = std::min<Index>(available, 2);
        const auto solved = solve_block<R>(space.value, tables, hamiltonian.value, options);
        const Index d = space.value.dimension(), n = space.alpha.orbital_count();
        const rdm::Electrons electrons{item.alpha_electrons, item.beta_electrons};
        // Of these small spaces only energy and spin in binary32 are not decisive.
        const auto within = [&](const R& defect, rdm::RoundingCheck check, const R& scale = R(1),
                                Index block = 0) -> bool {
            const auto limit = rdm::rounding_limit<R>(check, 2, d, n, electrons, scale, block);
            const bool separated =
                check != rdm::RoundingCheck::energy && check != rdm::RoundingCheck::spin;
            require(limit.has_value() == (separated || !std::is_same_v<R, Binary32>),
                    item.name + ": decisive checks");
            return !limit || defect <= *limit;
        };
        for (Index root = 0; root < options.roots; ++root) {
            const auto column = solved.roots.vectors.view().column(root);
            const auto one = reduced_density<R>(space.value, column, 1);
            const auto two = reduced_density<R>(space.value, column, 2);
            for (const auto* density : {&one, &two}) {
                for (Index k = 0; k <= density->order(); ++k) {
                    const Index exact = rdm::exact_block_trace(electrons, density->order(), k);
                    const R defect =
                        math::abs<R>(rdm::block_trace(*density, k) - math::from_integer<R>(exact));
                    require(exact == 0 ? defect == R(0)
                                       : within(defect / math::from_integer<R>(exact),
                                                rdm::RoundingCheck::trace),
                            item.name + ": trace");
                }
            }
            for (const auto removed :
                 {rdm::RemovedSpin::alpha, rdm::RemovedSpin::beta, rdm::RemovedSpin::summed}) {
                require(within(rdm::contraction_defect(rdm::partial_trace(two, removed), one),
                               rdm::RoundingCheck::contraction),
                        item.name + ": partial trace");
            }
            const auto bar_one = rdm::spin_sum_one(one);
            const auto bar_two = rdm::spin_sum_two(two);
            const R spin = solved.spin_squared(root);
            const R both = rdm::spin_squared(two, R(1));
            const R summed = rdm::spin_squared_summed(electrons, bar_two, R(1));
            require(within(math::abs<R>(both - spin), rdm::RoundingCheck::spin) &&
                        within(math::abs<R>(summed - spin), rdm::RoundingCheck::spin),
                    item.name + ": spin");
            const auto integral = [&](Index p, Index q, Index r, Index s) -> R {
                return hamiltonian.source.value(p, q, r, s);
            };
            const R energy =
                rdm::energy<R>(hamiltonian.value.core_energy, hamiltonian.value.one_body.view(),
                               integral, bar_one.view(), bar_two, R(1));
            // The absolute sum of the energy is at least |E_core|, so the
            // limit is conservative.
            require(within(math::abs<R>(energy - solved.roots.values(root)),
                           rdm::RoundingCheck::energy, math::abs<R>(hamiltonian.value.core_energy)),
                    item.name + ": energy");
            for (const auto condition : {rdm::Condition::p, rdm::Condition::q, rdm::Condition::g}) {
                for (const auto& block : rdm::condition_blocks(condition, item.orbitals.labels)) {
                    auto matrix = rdm::condition_matrix(block, one, two, R(1));
                    const auto lowest = rdm::lowest_eigenvalue<R>(matrix.view());
                    require(lowest && within(-*lowest, rdm::RoundingCheck::eigenvalue, R(1),
                                             block.dimension),
                            item.name + ": condition");
                }
            }
            ++states;
        }
    }
    require(states > 60, "number of solved states");
}

// The limit of every check at the largest full CI spaces of the four regimes:
// the smaller of unit and cap, or none from the given regime on.
template <RealScalar R> void limit_table(const std::array<int, 5>& decisive) {
    using rdm::RoundingCheck;
    const RoundingCheck checks[]{RoundingCheck::trace, RoundingCheck::contraction,
                                 RoundingCheck::spin, RoundingCheck::energy,
                                 RoundingCheck::eigenvalue};
    const int caps[]{10, 9, 16, 20, 15};
    const Index sizes[][3]{{441, 7, 5}, {4900, 8, 4}, {63504, 10, 5}, {853776, 12, 6}};
    const R epsilon = scalar_traits<R>::epsilon();
    for (std::size_t c = 0; c < decisive.size(); ++c) {
        for (int regime = 0; regime < 4; ++regime) {
            const auto [d, n, spin] = sizes[regime];
            const auto limit = rdm::rounding_limit<R>(checks[c], 2, d, n, {spin, spin}, R(3), 8);
            require(limit.has_value() == (regime < decisive[c]), "decisive regimes");
            if (!limit) {
                continue;
            }
            const R count = math::from_integer<R>(2 * spin);
            R expected =
                R(32) * epsilon * math::sqrt(math::from_integer<R>(d)) * math::from_integer<R>(n);
            if (checks[c] == RoundingCheck::contraction) {
                expected *= count;
            } else if (checks[c] == RoundingCheck::spin) {
                expected *= count * count;
            } else if (checks[c] == RoundingCheck::eigenvalue) {
                expected += R(256) * epsilon;
            }
            expected = math::min(expected, R(R(1) / math::from_integer<R>(Index{1} << caps[c])));
            if (checks[c] == RoundingCheck::energy || checks[c] == RoundingCheck::eigenvalue) {
                expected *= R(3);
            }
            require(math::abs(R(*limit - expected)) <= R(16) * epsilon * expected,
                    "value of the limit");
        }
    }
}

// What is refused, and that nothing valid is.
template <RealScalar R> void limit_arguments() {
    using rdm::RoundingCheck;
    const auto wrong = ErrorKind::internal_error;
    constexpr Index largest = std::numeric_limits<Index>::max();
    const R infinity = R(1) / R(0), undefined = infinity - infinity;
    const auto limit = [](RoundingCheck check, Index order, Index d, Index n,
                          rdm::Electrons electrons, const R& scale = R(1)) {
        return rdm::rounding_limit<R>(check, order, d, n, electrons, scale, 8);
    };
    for (const auto check : {RoundingCheck::energy, RoundingCheck::eigenvalue}) {
        for (const R& scale : {infinity, undefined, R(-1), R(-infinity)}) {
            refuses(wrong, [&] { limit(check, 2, 36, 4, {2, 2}, scale); }, "scale");
            // The same where no limit would be returned.
            refuses(wrong, [&] { limit(check, 3, 36, 4, {2, 2}, scale); }, "scale, order 3");
            refuses(
                wrong, [&] { limit(check, 2, largest, 60, {2, 2}, scale); },
                "scale, unmeasured size");
        }
    }
    const auto spin = RoundingCheck::spin;
    for (const auto electrons :
         {rdm::Electrons{5, 0}, {0, 5}, {-1, 2}, {2, -1}, {largest, 1}, {1, largest}}) {
        refuses(wrong, [&] { limit(spin, 2, 36, 4, electrons); }, "electrons");
        refuses(wrong, [&] { limit(spin, 3, 36, 4, electrons); }, "electrons, order 3");
        refuses(
            wrong, [&] { limit(spin, 2, largest, 4, electrons); }, "electrons, unmeasured size");
    }
    refuses(wrong, [&] { limit(spin, 0, 36, 4, {2, 2}); }, "order 0");
    refuses(wrong, [&] { limit(spin, 5, 36, 4, {2, 2}); }, "order 5");
    refuses(wrong, [&] { limit(spin, 2, 0, 4, {2, 2}); }, "no determinant");
    refuses(wrong, [&] { limit(spin, 2, 36, -1, {0, 0}); }, "negative orbitals");
    refuses(
        wrong, [] { rdm::rounding_limit<R>(RoundingCheck::trace, 2, 36, 4, {2, 2}, R(1), -1); },
        "negative dimension");

    const auto trace = RoundingCheck::trace;
    for (const auto electrons : {rdm::Electrons{4, 4}, {4, 0}, {0, 4}, {0, 0}}) {
        require(limit(trace, 2, 1, 4, electrons).has_value(), "filled and exhausted spins");
    }
    // Valid, although the sum of the populations is beyond Index.
    require(!limit(trace, 2, largest, largest, {largest, largest}), "very large size");
    // A scale of the energy multiplies; one of an eigenvalue counts from one.
    for (const auto check : {RoundingCheck::energy, RoundingCheck::eigenvalue}) {
        const auto unit = limit(check, 2, 36, 4, {2, 2});
        const std::optional<R> quarter = limit(check, 2, 36, 4, {2, 2}, R(1) / R(4));
        const auto zero = limit(check, 2, 36, 4, {2, 2}, R(0));
        const auto large = limit(check, 2, 36, 4, {2, 2}, scalar_traits<R>::largest());
        if (check == RoundingCheck::energy && std::is_same_v<R, Binary32>) {
            require(!unit && !quarter && !zero && !large, "energy in binary32");
            continue;
        }
        require(unit && quarter && zero && large, "finite scales");
        const bool energy = check == RoundingCheck::energy;
        require(*quarter == (energy ? R(*unit / R(4)) : *unit) && *zero == (energy ? R(0) : *unit),
                "a scale below one");
        require(math::is_finite(*large) && *large > R(1), "the largest scale");
    }
}

// Ten orbitals and one determinant below, at and above the bound of a regime.
template <RealScalar R>
std::array<std::optional<R>, 3> around(rdm::RoundingCheck check, Index bound) {
    const Index d = bound / 10 * (bound / 10);
    std::array<std::optional<R>, 3> result;
    for (Index i = 0; i < 3; ++i) {
        result[static_cast<std::size_t>(i)] =
            rdm::rounding_limit<R>(check, 2, d - 1 + i, 10, {5, 5}, R(1), 8);
    }
    return result;
}

template <RealScalar R> bool block_has_limit(Index dimension) {
    return rdm::rounding_limit<R>(rdm::RoundingCheck::eigenvalue, 2, 36, 4, {2, 2}, R(1), dimension)
        .has_value();
}

void limit_bounds() {
    using rdm::RoundingCheck;
    const auto ends = [](const auto& limits) { return limits[0] && limits[1] && !limits[2]; };
    const auto none = [](const auto& limits) { return !limits[0] && !limits[1] && !limits[2]; };
    const auto grows = [](const auto& limits) -> bool {
        return limits[0] && limits[1] && limits[2] && *limits[0] < *limits[1] &&
               *limits[1] < *limits[2];
    };
    // R1 and R2 have the same rules: nothing happens at 200.
    require(grows(around<Binary32>(RoundingCheck::trace, 200)) &&
                *around<Binary32>(RoundingCheck::trace, 200)[1] ==
                    math::from_integer<Binary32>(6400) * scalar_traits<Binary32>::epsilon() &&
                none(around<Binary32>(RoundingCheck::spin, 200)) &&
                none(around<Binary32>(RoundingCheck::energy, 200)),
            "binary32 at 200");
    require(ends(around<Binary32>(RoundingCheck::trace, 600)), "binary32 trace at 600");
    require(ends(around<Binary32>(RoundingCheck::eigenvalue, 2600)), "binary32 eigenvalue at 2600");
    require(ends(around<Binary32>(RoundingCheck::contraction, 12000)),
            "binary32 contraction at 12000");
    for (const auto check : {RoundingCheck::trace, RoundingCheck::contraction, RoundingCheck::spin,
                             RoundingCheck::energy, RoundingCheck::eigenvalue}) {
        for (const Index bound : {200, 600, 2600}) {
            require(grows(around<Binary64>(check, bound)), "binary64 below 12000");
        }
        require(ends(around<Binary64>(check, 12000)), "binary64 at 12000");
    }
    require(block_has_limit<Binary32>(1152) && !block_has_limit<Binary32>(1153) &&
                block_has_limit<Binary64>(1152) && !block_has_limit<Binary64>(1153),
            "largest dimension of a condition block");
}

// The numbers of the calibration: the magnitude is drawn before the sign.
void generator_checks() {
    testing::Dyadic number;
    std::mt19937_64 engine(20261223);
    for (int i = 0; i < 1000; ++i) {
        const std::uint64_t first = engine();
        const std::uint64_t second = engine();
        const Index magnitude = static_cast<Index>(first >> 12) % 1025;
        require(number.numerator() == ((second >> 40 & 1) != 0 ? magnitude : -magnitude),
                "order of the random draws");
    }
}

void limit_checks() {
    using rdm::RoundingCheck;
    const auto limit = [](Index order, Index d, Index n, Index dimension = 0) {
        return rdm::rounding_limit<Binary32>(RoundingCheck::eigenvalue, order, d, n, {2, 2}, 1,
                                             dimension);
    };
    require(limit(2, 36, 4, 10).has_value() && !limit(3, 36, 4, 10) && !limit(4, 36, 4, 10),
            "orders 3 and 4 are not calibrated");
    require(!limit(2, std::numeric_limits<Index>::max(), 60, 10), "unmeasured regime");
    require(!limit(2, 36, 4, std::numeric_limits<Index>::max()), "unmeasured dimension");
    require(!rdm::rounding_limit<Binary64>(RoundingCheck::trace, 2, 853776, 13, {6, 6}),
            "beyond the largest regime");
    require(rdm::rounding_limit<Binary64>(RoundingCheck::trace, 2, 853776, 12, {6, 6}).has_value(),
            "largest regime");
    limit_table<Binary32>({2, 4, 0, 0, 3});
    limit_table<Binary64>({4, 4, 4, 4, 4});
}

// Refuses a fraction instead of cutting it off.
template <RealScalar R> Index exact_integer(const R& component, const R& bound) {
    require(math::is_finite(component) && math::abs(component) <= bound,
            "a dumped component is not finite or out of range");
    const Index integer = static_cast<Index>(component);
    require(math::from_integer<R>(integer) == component, "a dumped component is not an integer");
    return integer;
}

// `states` is the number of determinants. Each adds at most one product of two
// coefficients with components up to 2, so 8 to a component of an element.
template <typename Value>
void dump_density(Index n, Index order, Index states, const Value& element) {
    const Complex::value_type bound = math::from_integer<Complex::value_type>(8 * states);
    std::vector<std::vector<Index>> tuples;
    for (Index p = 0; p < 2 * n; ++p) {
        if (order == 1) {
            tuples.push_back({p});
        }
        for (Index q = p + 1; order == 2 && q < 2 * n; ++q) {
            tuples.push_back({p, q});
        }
    }
    for (const auto& upper : tuples) {
        for (const auto& lower : tuples) {
            const Complex value = element(upper, lower);
            if (upper <= lower && value != Complex(0)) {
                std::cout << "density " << order;
                for (const auto* tuple : {&upper, &lower}) {
                    for (const Index p : *tuple) {
                        std::cout << ' ' << p;
                    }
                }
                std::cout << ' ' << exact_integer(value.real(), bound) << ' '
                          << exact_integer(value.imag(), bound) << '\n';
            }
        }
    }
}

// For every case a real state through the library and a complex state through
// the kernel, with several chunks and tiles.
void dump() {
    for (const Case& item : cases()) {
        const Space space(item);
        const Index n = space.alpha.orbital_count(), d = space.value.dimension();
        const auto patterns = testing::determinants(space.value);
        const auto re = integers(d, 1), im = integers(d, 2);
        for (const bool is_real : {true, false}) {
            std::cout << "ci " << item.name << (is_real ? "/real " : "/complex ") << n << '\n';
            const auto real_column = convert<Binary64>(re);
            linalg::Vector<Complex> column(d);
            for (Index i = 0; i < d; ++i) {
                const auto at = static_cast<std::size_t>(i);
                column(i) = Complex(math::from_integer<Binary64>(re[at]),
                                    math::from_integer<Binary64>(is_real ? 0 : im[at]));
                std::cout << "coefficient " << patterns[at] << ' ' << re[at] << ' '
                          << (is_real ? 0 : im[at]) << '\n';
            }
            for (Index order = 1; order <= 2; ++order) {
                if (is_real) {
                    const auto density =
                        reduced_density<Binary64>(space.value, real_column.view(), order);
                    dump_density(n, order, d, [&](const auto& upper, const auto& lower) {
                        return Complex(density.element(upper, lower));
                    });
                    continue;
                }
                const ci::detail::DensityLimits limits{3, 2};
                const rdm::Electrons electrons{item.alpha_electrons, item.beta_electrons};
                linalg::Vector<Complex> values(rdm::density_length(n, order));
                for (const auto& step : ci::detail::density_steps(n, electrons, order, limits)) {
                    const Index offset = rdm::block_offset(n, order, step.k_alpha);
                    const Index length = rdm::block_offset(n, order, step.k_alpha + 1) - offset;
                    ci::detail::add_spin_block<Complex>(
                        space.value, column.view(), order, step, limits,
                        linalg::VectorView<Complex>(values.data() + offset, length, 1));
                }
                dump_density(n, order, d, [&](const auto& upper, const auto& lower) {
                    std::vector<Index> spins[2][2];
                    for (const Index p : upper) {
                        spins[0][p < n ? 0 : 1].push_back(p % n);
                    }
                    for (const Index p : lower) {
                        spins[1][p < n ? 0 : 1].push_back(p % n);
                    }
                    if (spins[0][0].size() != spins[1][0].size()) {
                        return Complex(0);
                    }
                    const Index row = rdm::canonical_position(n, spins[0][0], spins[0][1]);
                    const Index col = rdm::canonical_position(n, spins[1][0], spins[1][1]);
                    const Complex value = values(rdm::packed_position(
                        n, order, std::ssize(spins[0][0]), std::min(row, col), std::max(row, col)));
                    return row <= col ? value : std::conj(value);
                });
            }
        }
    }
    std::cout << "end\n";
}

template <RealScalar R> void run(const char* type) {
    try {
        limit_arguments<R>();
        exact_checks<R>();
        solved_states<R>();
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
            dump();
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
        require(argc == 1, "usage: test_ci_density [mpfr | --dump]");
        size_checks();
        limit_checks();
        limit_bounds();
        generator_checks();
        library_boundaries();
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

// M8 parts B and C: calibration of the rounding checks (docs/verification/rdm.md,
// "Calibration of orders 1 and 2" and "Calibration of orders 3 and 4").
//
//   calibrate_ci_density                    orders 1 and 2, regimes R1 and R2, every
//                                           type; fails if a limit does not separate
//   calibrate_ci_density high               the same for orders 3 and 4, small cases
//   calibrate_ci_density TYPE|faults CASE   print the measurements of one case
//   calibrate_ci_density TYPE|faults CASE ORDER     the same for order 3 or 4
#include "density_reference.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/rdm/conditions.hpp"
#include "mahoqc/rdm/derived.hpp"
#include "mahoqc/rdm/limits.hpp"

#include <array>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using rdm::RoundingCheck;

struct Item {
    std::string name;
    Index regime;
    ActiveOrbitals orbitals;
    Index alpha, beta;
    Model model;
};

ActiveOrbitals orbitals(Index closed, Index open, Index rest, bool labels) {
    ActiveOrbitals result;
    const Index n = closed + open + rest;
    for (Index p = 0; p < n; ++p) {
        result.classes.push_back(closed + open == 0  ? OrbitalClass::active
                                 : p < closed        ? OrbitalClass::closed
                                 : p < closed + open ? OrbitalClass::open
                                                     : OrbitalClass::virtual_orbital);
        result.labels.push_back(labels ? static_cast<LabelCode>(p % 4) : 0);
    }
    result.label_order = labels ? std::vector<LabelCode>{0, 1, 2, 3} : std::vector<LabelCode>{0};
    return result;
}

std::vector<Item> items() {
    return {{"fci-4", 1, orbitals(0, 0, 4, false), 2, 2, Model::fci},
            {"fci-5", 1, orbitals(0, 0, 5, false), 3, 2, Model::fci},
            {"fci-7", 1, orbitals(0, 0, 7, false), 5, 5, Model::fci},
            {"fci-6-labels", 1, orbitals(0, 0, 6, true), 3, 3, Model::fci},
            {"cis-7", 1, orbitals(2, 0, 5, false), 2, 2, Model::cis},
            {"cisd-7", 1, orbitals(3, 0, 4, false), 3, 3, Model::cisd},
            {"cisd-7-open", 1, orbitals(2, 1, 4, false), 3, 2, Model::cisd},
            {"fci-8", 2, orbitals(0, 0, 8, false), 4, 4, Model::fci},
            {"fci-8-labels", 2, orbitals(0, 0, 8, true), 4, 4, Model::fci},
            {"fci-10", 3, orbitals(0, 0, 10, false), 5, 5, Model::fci},
            {"cisd-24", 3, orbitals(4, 0, 20, false), 4, 4, Model::cisd},
            {"fci-12", 4, orbitals(0, 0, 12, false), 6, 6, Model::fci}};
}

// The cases of orders 3 and 4: the CISD case of 24 orbitals is replaced.
std::vector<Item> high_items() {
    auto list = items();
    std::erase_if(list, [](const Item& item) { return item.name == "cisd-24"; });
    list.push_back({"cisd-9", 2, orbitals(4, 0, 5, false), 4, 4, Model::cisd});
    list.push_back({"cisd-14", 3, orbitals(4, 0, 10, false), 4, 4, Model::cisd});
    return list;
}

constexpr std::size_t check_count = 7;
constexpr std::array<const char*, check_count> names{"trace",    "contraction", "spin", "energy",
                                                     "one_hole", "q",           "g"};
constexpr std::array<RoundingCheck, check_count> kinds{
    RoundingCheck::trace,     RoundingCheck::contraction, RoundingCheck::spin,
    RoundingCheck::energy,    RoundingCheck::eigenvalue,  RoundingCheck::eigenvalue,
    RoundingCheck::eigenvalue};

// An observation that is not finite stops the calibration: a later maximum
// could hide it, and a check without a limit would never report it.
template <RealScalar R> const R& finite(const R& value, const std::string& what) {
    if (!math::is_finite(value)) {
        throw std::runtime_error(what + " is not finite");
    }
    return value;
}

template <RealScalar R> struct Defects {
    std::array<R, check_count> value{};
    std::array<Index, check_count> dimension{}; // of the largest condition block
    void raise(std::size_t check, const R& defect) {
        finite(defect, std::string("a defect of ") + names[check]);
        if (!(defect <= value[check])) {
            value[check] = defect;
        }
    }
};

// max(1, |M|_F / sqrt(d)) from the sum of the squared elements.
template <RealScalar R> R condition_scale(const R& square, Index dimension) {
    if (!(finite<R>(square, "a squared norm") >= R(0))) {
        throw std::runtime_error("a squared norm is negative");
    }
    const R scale = math::sqrt(R(square / math::from_integer<R>(dimension)));
    return math::max(R(1), finite<R>(scale, "the scale of a condition matrix"));
}

// max(0, -lowest) / scale.
template <RealScalar R> R eigenvalue_defect(const std::optional<R>& lowest, const R& scale) {
    if (!lowest) {
        throw std::runtime_error("a condition matrix has no eigenvalue");
    }
    const R ratio = -finite<R>(*lowest, "a lowest eigenvalue") / scale;
    return math::max(R(0), finite<R>(ratio, "a lowest eigenvalue divided by its scale"));
}

// The planned vector, normalized in the type under test.
template <RealScalar R> linalg::Vector<R> planned_vector(const CiSpace& ci, bool decaying) {
    const Index alpha = ci.alpha().electrons(), beta = ci.beta().electrons();
    linalg::Vector<R> column(ci.dimension());
    const Index n = ci.alpha().orbital_count();
    testing::Dyadic number;
    const auto patterns = testing::determinants(ci);
    Index least = 2 * n, reference = 0;
    for (Index i = 0; i < column.size(); ++i) {
        column(i) = number.value<R>();
        const auto pattern = patterns[static_cast<std::size_t>(i)];
        const testing::Pattern low =
            ((testing::Pattern{1} << alpha) - 1) | (((testing::Pattern{1} << beta) - 1) << n);
        const Index level = std::popcount(pattern & ~low);
        for (Index l = 0; decaying && l < level; ++l) {
            column(i) /= R(8);
        }
        if (level < least) {
            least = level;
            reference = i;
        }
    }
    if (decaying) {
        column(reference) = R(1);
    }
    // Summed from small to large blocks of terms would hide nothing: the
    // rounding of the norm belongs to a clean state.
    R square(0);
    for (Index i = 0; i < column.size(); ++i) {
        square += column(i) * column(i);
    }
    const R norm = math::sqrt(square);
    for (Index i = 0; i < column.size(); ++i) {
        column(i) /= norm;
    }
    return column;
}

template <RealScalar R> struct Problem {
    const CiSpace& space;
    rdm::Electrons electrons;
    testing::TestHamiltonian<R> hamiltonian;
    linalg::Vector<R> column;
    R spin{0}, energy{0};

    Problem(const CiSpace& ci, bool decaying)
        : space(ci), electrons{ci.alpha().electrons(), ci.beta().electrons()},
          hamiltonian(ci.alpha().orbitals()), column(planned_vector<R>(ci, decaying)) {
        const ReplacementTable a(ci.alpha(), ci.alpha_groups()), b(ci.beta(), ci.beta_groups());
        const Replacements tables{a, b};
        spin = spin_expectation<R>(ci, tables, column.view());
        linalg::Vector<R> image(column.size());
        apply_hamiltonian<R>(ci, tables, hamiltonian.value, column.view(), image.view());
        for (Index i = 0; i < column.size(); ++i) {
            energy += column(i) * image(i);
        }
    }
};

enum class LaterFault { none, factor, factor_summed, exchanged, half, one_particle_sign, offset };

template <RealScalar R> void shift(rdm::DensityMatrix<R>& density) {
    for (Index k = 0; k <= density.order(); ++k) {
        const auto block = density.block(k);
        for (Index i = 0; i + 1 < block.size(); ++i) {
            block(i) = block(i + 1);
        }
        if (block.size() > 0) {
            block(block.size() - 1) = R(0);
        }
    }
}

template <RealScalar R>
Defects<R> measure(const Problem<R>& problem, rdm::DensityMatrix<R>& one,
                   rdm::DensityMatrix<R>& two, LaterFault fault = LaterFault::none) {
    Defects<R> defects;
    const Index n = one.orbitals();
    if (fault == LaterFault::offset) {
        shift(one);
        shift(two);
    }
    for (const auto* density : {&one, &two}) {
        for (Index k = 0; k <= density->order(); ++k) {
            const Index exact = rdm::exact_block_trace(problem.electrons, density->order(), k);
            if (exact != 0) {
                const R target = math::from_integer<R>(exact);
                defects.raise(0, math::abs<R>(rdm::block_trace(*density, k) - target) / target);
            }
        }
    }
    for (const auto removed :
         {rdm::RemovedSpin::alpha, rdm::RemovedSpin::beta, rdm::RemovedSpin::summed}) {
        auto partial = rdm::partial_trace(two, removed);
        if (fault == LaterFault::factor && removed != rdm::RemovedSpin::summed) {
            partial.factors.assign(2, removed == rdm::RemovedSpin::alpha ? problem.electrons.alpha
                                                                         : problem.electrons.beta);
        }
        if (fault == LaterFault::factor_summed && removed == rdm::RemovedSpin::summed) {
            partial.factors.assign(2, problem.electrons.alpha + problem.electrons.beta);
        }
        defects.raise(1, rdm::contraction_defect(partial, one));
    }
    const auto bar_one = rdm::spin_sum_one(one);
    const auto bar_two = rdm::spin_sum_two(two);
    defects.raise(2, math::abs<R>(rdm::spin_squared(two, R(1)) - problem.spin));
    defects.raise(
        2, math::abs<R>(rdm::spin_squared_summed(problem.electrons, bar_two, R(1)) - problem.spin));
    const auto& operators = problem.hamiltonian;
    const R half = R(1) / R(2);
    R sum = math::abs<R>(operators.value.core_energy);
    for (Index p = 0; p < n; ++p) {
        for (Index q = 0; q < n; ++q) {
            sum += math::abs<R>(operators.value.one_body(p, q) * bar_one(p, q));
            for (Index r = 0; r < n; ++r) {
                for (Index s = 0; s < n; ++s) {
                    sum += half *
                           math::abs<R>(operators.source.value(p, q, r, s) * bar_two(p, r, q, s));
                }
            }
        }
    }
    const R energy = rdm::energy<R>(
        operators.value.core_energy, operators.value.one_body.view(),
        [&](Index p, Index q, Index r, Index s) -> R {
            // The function pairs (pq|rs) with creation p, r and annihilation
            // q, s; the exchanged fault pairs it with annihilation s, q.
            const R value = fault == LaterFault::exchanged ? operators.source.value(p, s, r, q)
                                                           : operators.source.value(p, q, r, s);
            return fault == LaterFault::half ? R(value * R(2)) : value;
        },
        bar_one.view(), bar_two, R(1));
    if (!(finite<R>(sum, "the absolute sum of the energy") > R(0))) {
        throw std::runtime_error("the absolute sum of the energy is not positive");
    }
    defects.raise(3, math::abs<R>(energy - problem.energy) / sum);

    const auto lowest = [&](std::size_t check, linalg::Matrix<R>& matrix) {
        const Index d = matrix.rows();
        R square(0);
        for (Index j = 0; j < d; ++j) {
            for (Index i = 0; i < d; ++i) {
                square += matrix(i, j) * matrix(i, j);
            }
        }
        const R scale = condition_scale<R>(square, d);
        defects.raise(check, eigenvalue_defect<R>(rdm::lowest_eigenvalue<R>(matrix.view()), scale));
        defects.dimension[check] = std::max(defects.dimension[check], d);
    };
    for (Index spin = 0; spin < 2; ++spin) {
        linalg::Matrix<R> hole(n, n);
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q < n; ++q) {
                const Index upper[]{p + spin * n}, lower[]{q + spin * n};
                hole(p, q) = R(p == q ? 1 : 0) - one.element(upper, lower);
            }
        }
        lowest(4, hole);
    }
    if (fault == LaterFault::one_particle_sign) {
        for (Index i = 0; i < one.values().size(); ++i) {
            one.values()(i) = -one.values()(i);
        }
    }
    for (const auto& [condition, check] : {std::pair{rdm::Condition::q, std::size_t{5}},
                                           std::pair{rdm::Condition::g, std::size_t{6}}}) {
        for (const auto& block : rdm::condition_blocks(condition, one.labels())) {
            auto matrix = rdm::condition_matrix(block, one, two, R(1));
            lowest(check, matrix);
        }
    }
    return defects;
}

struct Named {
    const char* name;
    testing::Fault fault;
    LaterFault later;
    std::array<bool, check_count> relevant;
};

std::vector<Named> faults() {
    using enum LaterFault;
    constexpr bool x = true, o = false;
    const std::array<bool, check_count> phase{o, x, x, x, x, x, x}, missing{x, x, x, x, o, o, o};
    return {{"parity-alpha", {.alpha_parity = true}, none, phase},
            {"parity-beta", {.beta_parity = true}, none, phase},
            {"factor-spin", {}, factor, {o, x, o, o, o, o, o}},
            {"factor-summed", {}, factor_summed, {o, x, o, o, o, o, o}},
            {"energy-exchanged", {}, exchanged, {o, o, o, x, o, o, o}},
            {"energy-half", {}, half, {o, o, o, x, o, o, o}},
            {"model-rule", {.closed_holes = true}, none, missing},
            {"offset", {}, offset, {x, x, x, x, x, x, x}},
            {"rows", {.half_rows = true}, none, missing},
            {"columns", {.half_columns = true}, none, missing},
            {"label", {.omitted_label = true}, none, missing},
            {"sign-one-particle", {}, one_particle_sign, {o, o, o, o, o, x, x}}};
}

template <RealScalar R>
rdm::DensityMatrix<R> faulty(const CiSpace& space, const std::vector<testing::Pattern>& patterns,
                             const std::vector<R>& values, Index order,
                             const testing::Fault& fault) {
    const auto& active = space.alpha().orbitals();
    rdm::DensityMatrix<R> density(order, space.alpha().orbital_count(),
                                  {space.alpha().electrons(), space.beta().electrons()},
                                  active.labels);
    for (Index k = 0; k <= order; ++k) {
        const auto block = testing::reference_block<R>(patterns, values, active, order, k, fault);
        for (Index i = 0; i < density.block(k).size(); ++i) {
            density.block(k)(i) = block[static_cast<std::size_t>(i)];
        }
    }
    return density;
}

struct Strings {
    StringSpace alpha, beta;
    CiSpace space;
    explicit Strings(const Item& item)
        : alpha(item.orbitals, item.alpha), beta(item.orbitals, item.beta),
          space(alpha, beta, item.model, item.alpha - item.beta, 0) {}
    Strings(const Strings&) = delete;
    Strings& operator=(const Strings&) = delete;
};

template <RealScalar R> std::string short_text(const R& value) {
    std::string text = format_decimal(value);
    const auto exponent = text.find('e');
    return text.substr(0, std::min<std::size_t>(exponent, 6)) +
           (exponent == std::string::npos ? "" : text.substr(exponent));
}

template <RealScalar R> void clean(const Item& item, const char* type, bool print) {
    const Strings strings(item);
    for (const bool decaying : {false, true}) {
        const Problem<R> problem(strings.space, decaying);
        auto one = reduced_density<R>(strings.space, problem.column.view(), 1);
        auto two = reduced_density<R>(strings.space, problem.column.view(), 2);
        const auto defects = measure<R>(problem, one, two);
        for (std::size_t c = 0; c < check_count; ++c) {
            const auto limit = rdm::rounding_limit<R>(
                kinds[c], 2, strings.space.dimension(), strings.alpha.orbital_count(),
                problem.electrons, R(1), defects.dimension[c]);
            if (print) {
                std::cout << "clean " << type << " R" << item.regime << ' ' << item.name
                          << (decaying ? " decaying " : " flat ") << names[c] << ' '
                          << short_text(defects.value[c]) << " d=" << defects.dimension[c]
                          << " limit=" << (limit ? short_text(*limit) : "none") << std::endl;
            } else if (limit && !(R(8) * defects.value[c] < *limit)) {
                throw std::runtime_error(std::string(type) + ' ' + item.name + ' ' + names[c] +
                                         ": the headroom is lost: " + short_text(defects.value[c]));
            }
        }
    }
}

// Every decisive limit of every type is below a quarter of every visible defect.
template <RealScalar R> void compare_faults(const Item& item, bool print) {
    const Strings strings(item);
    const auto patterns = testing::determinants(strings.space);
    for (const bool decaying : {false, true}) {
        const Problem<R> problem(strings.space, decaying);
        std::vector<R> values;
        for (Index i = 0; i < problem.column.size(); ++i) {
            values.push_back(problem.column(i));
        }
        for (const Named& named : faults()) {
            auto one = faulty<R>(strings.space, patterns, values, 1, named.fault);
            auto two = faulty<R>(strings.space, patterns, values, 2, named.fault);
            const auto defects = measure<R>(problem, one, two, named.later);
            for (std::size_t c = 0; c < check_count; ++c) {
                const R& defect = defects.value[c];
                const bool visible = !(R(1000000000) * defect < R(1));
                if (print) {
                    std::cout << "fault R" << item.regime << ' ' << item.name
                              << (decaying ? " decaying " : " flat ") << named.name << ' '
                              << names[c] << ' ' << (visible ? "" : "unseen ")
                              << (named.relevant[c] ? "" : "other ") << short_text(defect)
                              << std::endl;
                    continue;
                }
                if (!visible || !named.relevant[c]) {
                    continue;
                }
                const auto detected = [&]<RealScalar Tested>() {
                    const auto limit = rdm::rounding_limit<Tested>(
                        kinds[c], 2, strings.space.dimension(), strings.alpha.orbital_count(),
                        problem.electrons, Tested(1), defects.dimension[c]);
                    if (limit && !(Tested(4) * *limit <= Tested(defect))) {
                        throw std::runtime_error(item.name + ' ' + named.name + ' ' + names[c] +
                                                 ": the margin is lost");
                    }
                };
                detected.template operator()<Binary32>();
                detected.template operator()<Binary64>();
            }
        }
    }
}

// Orders 3 and 4: the trace of `upper` and its contraction to `lower`.
constexpr std::array<RoundingCheck, 2> high_checks{RoundingCheck::trace,
                                                   RoundingCheck::contraction};

template <RealScalar R>
std::array<R, 2> measure_high(const rdm::DensityMatrix<R>& lower,
                              const rdm::DensityMatrix<R>& upper,
                              LaterFault fault = LaterFault::none) {
    Defects<R> defects;
    const rdm::Electrons electrons = upper.electrons();
    for (Index k = 0; k <= upper.order(); ++k) {
        const Index exact = rdm::exact_block_trace(electrons, upper.order(), k);
        if (exact != 0) {
            const R target = math::from_integer<R>(exact);
            defects.raise(0, math::abs<R>(rdm::block_trace(upper, k) - target) / target);
        }
    }
    const auto blocks = static_cast<std::size_t>(upper.order());
    for (const auto removed :
         {rdm::RemovedSpin::alpha, rdm::RemovedSpin::beta, rdm::RemovedSpin::summed}) {
        auto partial = rdm::partial_trace(upper, removed);
        if (fault == LaterFault::factor && removed != rdm::RemovedSpin::summed) {
            partial.factors.assign(blocks, removed == rdm::RemovedSpin::alpha ? electrons.alpha
                                                                              : electrons.beta);
        }
        if (fault == LaterFault::factor_summed && removed == rdm::RemovedSpin::summed) {
            partial.factors.assign(blocks, electrons.alpha + electrons.beta);
        }
        defects.raise(1, rdm::contraction_defect(partial, lower));
    }
    return {defects.value[0], defects.value[1]};
}

template <RealScalar Tested>
std::optional<Tested> high_limit(const Strings& strings, std::size_t check, Index order) {
    return rdm::rounding_limit<Tested>(high_checks[check], order, strings.space.dimension(),
                                       strings.alpha.orbital_count(),
                                       {strings.alpha.electrons(), strings.beta.electrons()});
}

template <RealScalar R>
void clean_high(const Item& item, const char* type, std::span<const Index> orders, bool print) {
    const Strings strings(item);
    for (const bool decaying : {false, true}) {
        const auto column = planned_vector<R>(strings.space, decaying);
        rdm::DensityMatrix<R> lower =
            reduced_density<R>(strings.space, column.view(), orders.front() - 1);
        for (const Index order : orders) {
            auto upper = reduced_density<R>(strings.space, column.view(), order);
            const auto defects = measure_high<R>(lower, upper);
            for (std::size_t c = 0; c < high_checks.size(); ++c) {
                const auto limit = high_limit<R>(strings, c, order);
                if (print) {
                    std::cout << "clean " << type << " R" << item.regime << ' ' << item.name
                              << (decaying ? " decaying " : " flat ") << names[c] << " k=" << order
                              << ' ' << short_text(defects[c])
                              << " limit=" << (limit ? short_text(*limit) : "none") << std::endl;
                } else if (limit && !(R(8) * defects[c] < *limit)) {
                    throw std::runtime_error(std::string(type) + ' ' + item.name + ' ' + names[c] +
                                             ": the headroom is lost: " + short_text(defects[c]));
                }
            }
            lower = std::move(upper);
        }
    }
}

std::vector<Named> high_faults() {
    auto list = faults();
    std::erase_if(list, [](const Named& named) {
        return named.later == LaterFault::exchanged || named.later == LaterFault::half ||
               named.later == LaterFault::one_particle_sign;
    });
    list.push_back({"disjoint", {.disjoint = true}, LaterFault::none, {}});
    return list;
}

template <RealScalar R>
void faults_high(const Item& item, std::span<const Index> orders, bool print) {
    const Strings strings(item);
    const auto patterns = testing::determinants(strings.space);
    for (const bool decaying : {false, true}) {
        const auto column = planned_vector<R>(strings.space, decaying);
        std::vector<R> values;
        for (Index i = 0; i < column.size(); ++i) {
            values.push_back(column(i));
        }
        const auto build = [&](Index order, const testing::Fault& fault) {
            return faulty<R>(strings.space, patterns, values, order, fault);
        };
        for (const Index order : orders) {
            for (const Named& named : high_faults()) {
                // Without closed orbitals the model rule drops nothing.
                if (named.fault.closed_holes && !strings.alpha.truncated()) {
                    continue;
                }
                rdm::DensityMatrix<R> lower =
                    build(order - 1, named.fault.disjoint ? testing::Fault{} : named.fault);
                auto upper = build(order, named.fault);
                if (named.later == LaterFault::offset) {
                    shift(lower);
                    shift(upper);
                }
                const auto defects = measure_high<R>(lower, upper, named.later);
                for (std::size_t c = 0; c < high_checks.size(); ++c) {
                    const R& defect = defects[c];
                    const bool visible = !(R(1000000000) * defect < R(1));
                    if (print) {
                        std::cout << "fault R" << item.regime << ' ' << item.name
                                  << (decaying ? " decaying " : " flat ") << named.name << ' '
                                  << names[c] << " k=" << order << ' ' << (visible ? "" : "unseen ")
                                  << (named.relevant[c] ? "" : "other ") << short_text(defect)
                                  << std::endl;
                        continue;
                    }
                    if (named.fault.disjoint && visible) {
                        throw std::runtime_error(item.name +
                                                 ": a trace sees elements without a common index");
                    }
                    if (!visible || !named.relevant[c]) {
                        continue;
                    }
                    const auto detected = [&]<RealScalar Tested>() {
                        const auto limit = high_limit<Tested>(strings, c, order);
                        if (limit && !(Tested(4) * *limit <= Tested(defect))) {
                            throw std::runtime_error(item.name + ' ' + named.name + ' ' + names[c] +
                                                     ": the margin is lost");
                        }
                    };
                    detected.template operator()<Binary32>();
                    detected.template operator()<Binary64>();
                }
            }
        }
    }
}

void run_high(const Item& item, std::string_view type, std::span<const Index> orders) {
    const bool print = !type.empty();
    const auto wanted = [&](std::string_view name) { return !print || type == name; };
    if (wanted("faults")) {
        faults_high<Binary64>(item, orders, print);
    }
    if (wanted("binary32")) {
        clean_high<Binary32>(item, "binary32", orders, print);
    }
    if (wanted("binary64")) {
        clean_high<Binary64>(item, "binary64", orders, print);
    }
#if defined(MAHOQC_ENABLE_BINARY128)
    if (wanted("binary128")) {
        clean_high<Binary128>(item, "binary128", orders, print);
    }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (wanted("mpfr")) {
        clean_high<MultiPrecision>(item, "mpfr", orders, print);
    }
#endif
}

// The guards above see an infinity and a NaN.
template <RealScalar R> void guard_checks() {
    const R infinity = R(1) / R(0), undefined = infinity - infinity;
    const auto refused = [](auto action) {
        try {
            action();
        } catch (const std::runtime_error&) {
            return;
        }
        throw std::logic_error("an observation that is not finite is not refused");
    };
    for (const R& bad : {infinity, undefined, R(-infinity)}) {
        for (std::size_t check = 0; check < check_count; ++check) {
            refused([&] { Defects<R>{}.raise(check, bad); });
        }
        refused([&] { condition_scale<R>(bad, 4); });
        refused([&] { eigenvalue_defect<R>(bad, R(1)); });
    }
    refused([] { eigenvalue_defect<R>(R(-1), R(0)); });
    refused([] { condition_scale<R>(R(-1), 4); });
    refused([] { eigenvalue_defect<R>(std::nullopt, R(1)); });
    if (condition_scale<R>(R(16), 4) != R(2) || condition_scale<R>(R(0), 4) != R(1) ||
        eigenvalue_defect<R>(R(-3), R(2)) != R(3) / R(2) ||
        eigenvalue_defect<R>(R(3), R(2)) != R(0)) {
        throw std::logic_error("a finite observation is changed");
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        const std::string_view first = argc > 1 ? argv[1] : "";
        if (argc > 4 || (argc == 2 && first != "high")) {
            throw std::runtime_error("usage: calibrate_ci_density [high | TYPE|faults CASE [3|4]]");
        }
        if (argc == 2 || argc == 4) {
            const std::string_view wanted = argc == 4 ? argv[3] : "";
            if (argc == 4 && wanted != "3" && wanted != "4") {
                throw std::runtime_error("an order is 3 or 4");
            }
            const std::vector<Index> orders =
                argc == 2 ? std::vector<Index>{3, 4} : std::vector<Index>{wanted == "3" ? 3 : 4};
            // Every fault and both decisions in a short time; the records have the rest.
            constexpr std::string_view short_list[]{"fci-4", "fci-5", "cisd-7-open",
                                                    "fci-6-labels"};
            bool known = false;
            for (const Item& item : high_items()) {
                if (argc == 4 ? item.name == argv[2]
                              : std::ranges::find(short_list, item.name) != std::end(short_list)) {
                    known = true;
                    run_high(item, argc == 4 ? first : "", orders);
                }
            }
            if (!known) {
                throw std::runtime_error("unknown case");
            }
            return 0;
        }
        const std::string_view type = argc == 3 ? argv[1] : "";
        if (argc == 1) {
            guard_checks<Binary32>();
            guard_checks<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            guard_checks<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
            guard_checks<MultiPrecision>();
#endif
        }
        bool found = false;
        for (const Item& item : items()) {
            const bool print = argc == 3;
            if (print ? item.name != argv[2] : item.regime > 2) {
                continue;
            }
            found = true;
            if (print) {
                const Strings strings(item);
                std::cout << "case " << item.name << " determinants " << strings.space.dimension()
                          << " orbitals " << strings.alpha.orbital_count() << " electrons "
                          << item.alpha + item.beta << std::endl;
            }
            const auto wanted = [&](std::string_view name) { return !print || type == name; };
            if (wanted("faults")) {
                compare_faults<Binary64>(item, print);
            }
            if (wanted("binary32")) {
                clean<Binary32>(item, "binary32", print);
            }
            if (wanted("binary64")) {
                clean<Binary64>(item, "binary64", print);
            }
#if defined(MAHOQC_ENABLE_BINARY128)
            if (wanted("binary128")) {
                clean<Binary128>(item, "binary128", print);
            }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
            if (wanted("mpfr")) {
                clean<MultiPrecision>(item, "mpfr", print);
            }
#endif
        }
        if (!found) {
            throw std::runtime_error("unknown case");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}

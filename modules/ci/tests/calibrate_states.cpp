// M8 part D: calibration of the transition trace and of the lowest eigenvalues
// of T1, T2 and T2' (docs/verification/rdm.md, "Calibration of transitions and
// three-index conditions").
//
//   calibrate_ci_states                    regimes R1 and R2, small cases, every type;
//                                          fails if a limit does not separate
//   calibrate_ci_states TYPE|faults CASE   print the measurements of one case; a case
//                                          of transitions begins with "pair-"
#include "calibration.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/rdm/conditions.hpp"
#include "mahoqc/rdm/limits.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <string_view>
#include <unordered_map>

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using namespace mahoqc::ci::testing;
using rdm::RoundingCheck;

ActiveOrbitals with_labels(ActiveOrbitals orbitals, LabelCode count) {
    for (std::size_t p = 0; p < orbitals.labels.size(); ++p) {
        orbitals.labels[p] = static_cast<LabelCode>(p) % count;
    }
    orbitals.label_order.clear();
    for (LabelCode label = 0; label < count; ++label) {
        orbitals.label_order.push_back(label);
    }
    return orbitals;
}

std::vector<Item> condition_items() {
    return {{"fci-4", 1, orbitals(0, 0, 4, false), 2, 2, Model::fci},
            {"fci-5", 1, orbitals(0, 0, 5, false), 3, 2, Model::fci},
            {"fci-6-labels", 1, orbitals(0, 0, 6, true), 3, 3, Model::fci},
            {"cis-7-labels", 1, orbitals(2, 0, 5, true), 2, 2, Model::cis},
            {"cisd-7-labels", 1, orbitals(3, 0, 4, true), 3, 3, Model::cisd},
            {"fci-7", 1, orbitals(0, 0, 7, false), 5, 5, Model::fci},
            {"fci-8-labels", 2, orbitals(0, 0, 8, true), 4, 4, Model::fci},
            {"fci-8", 2, orbitals(0, 0, 8, false), 4, 4, Model::fci},
            {"cisd-14-labels", 2, orbitals(4, 0, 10, true), 4, 4, Model::cisd},
            {"fci-10-labels", 3, orbitals(0, 0, 10, true), 5, 5, Model::fci},
            {"fci-10", 3, orbitals(0, 0, 10, false), 5, 5, Model::fci},
            {"fci-12-eight", 4, with_labels(orbitals(0, 0, 12, true), 8), 6, 6, Model::fci},
            {"fci-12-labels", 4, orbitals(0, 0, 12, true), 6, 6, Model::fci}};
}

// The spaces of part B, and two pairs of CIS with CISD.
struct PairItem {
    Item bra;
    bool cisd_ket = false;
};

std::vector<PairItem> pair_items() {
    return {{{"pair-fci-4", 1, orbitals(0, 0, 4, false), 2, 2, Model::fci}},
            {{"pair-fci-5", 1, orbitals(0, 0, 5, false), 3, 2, Model::fci}},
            {{"pair-fci-7", 1, orbitals(0, 0, 7, false), 5, 5, Model::fci}},
            {{"pair-fci-6-labels", 1, orbitals(0, 0, 6, true), 3, 3, Model::fci}},
            {{"pair-cis-7", 1, orbitals(2, 0, 5, false), 2, 2, Model::cis}},
            {{"pair-cisd-7", 1, orbitals(3, 0, 4, false), 3, 3, Model::cisd}},
            {{"pair-cisd-7-open", 1, orbitals(2, 1, 4, false), 3, 2, Model::cisd}},
            {{"pair-cis-cisd-7", 1, orbitals(3, 0, 4, false), 3, 3, Model::cis}, true},
            {{"pair-fci-8", 2, orbitals(0, 0, 8, false), 4, 4, Model::fci}},
            {{"pair-fci-8-labels", 2, orbitals(0, 0, 8, true), 4, 4, Model::fci}},
            {{"pair-cis-cisd-9", 2, orbitals(4, 0, 5, false), 4, 4, Model::cis}, true},
            {{"pair-fci-10", 3, orbitals(0, 0, 10, false), 5, 5, Model::fci}},
            {{"pair-cisd-24", 3, orbitals(4, 0, 20, false), 4, 4, Model::cisd}},
            {{"pair-fci-12", 4, orbitals(0, 0, 12, false), 6, 6, Model::fci}}};
}

// The regime is part of the plan; a wrong one would mix up the results.
void check_regime(const Item& item, Index determinants) {
    const Index n = std::ssize(item.orbitals.classes);
    const Index square = determinants * n * n;
    const Index regime = square <= 200 * 200     ? 1
                         : square <= 600 * 600   ? 2
                         : square <= 2600 * 2600 ? 3
                                                 : 4;
    if (regime != item.regime || square > Index{12000} * 12000) {
        throw std::runtime_error(item.name + " is not in its regime");
    }
}

// ---- T1, T2 and T2' ----

constexpr std::array<const char*, 3> condition_names{"t1", "t2", "t2_prime"};

enum class Later {
    none,
    offset,
    one_sign,
    two_sign,
    constant,
    doubled,
    halved,
    dropped,
    border_sign
};

struct ConditionFault {
    const char* name;
    Fault fault;
    Later later;
    std::array<bool, 3> relevant;
};

std::vector<ConditionFault> condition_faults() {
    using enum Later;
    return {{"parity-alpha", {.alpha_parity = true}, none, {true, true, true}},
            {"parity-beta", {.beta_parity = true}, none, {true, true, true}},
            {"offset", {}, offset, {true, true, true}},
            {"sign-one-particle", {}, one_sign, {true, true, true}},
            {"sign-two-particle", {}, two_sign, {true, true, true}},
            {"constant", {}, constant, {true, false, false}},
            {"border-doubled", {}, doubled, {false, false, true}},
            {"border-halved", {}, halved, {}},
            {"border-dropped", {}, dropped, {}},
            {"border-sign", {}, border_sign, {}}};
}

template <RealScalar R> struct Observed {
    std::array<R, 3> defect{};
    std::array<Index, 3> dimension{};
    std::array<R, 3> ratio{}; // the largest defect in units of the scale of its own block
};

template <RealScalar R> R condition_unit(Index dimension, Index determinants, Index orbitals) {
    return R(32) * scalar_traits<R>::epsilon() *
           (math::from_integer<R>(dimension) +
            math::sqrt(math::from_integer<R>(determinants)) * math::from_integer<R>(orbitals));
}

template <RealScalar R> R scale_of(linalg::ConstMatrixView<R> matrix, Index dimension) {
    R square(0);
    for (Index j = 0; j < dimension; ++j) {
        for (Index i = 0; i < dimension; ++i) {
            square += matrix(i, j) * matrix(i, j);
        }
    }
    return condition_scale<R>(square, dimension);
}

// `visit(check, dimension, defect)` is called for every block.
template <RealScalar R, typename Visit>
Observed<R> measure(rdm::DensityMatrix<R>& one, rdm::DensityMatrix<R>& two, Index determinants,
                    Later later, Visit visit) {
    using enum Later;
    if (later == offset) {
        shift(one);
        shift(two);
    }
    const auto negate = [](rdm::DensityMatrix<R>& density) {
        for (Index i = 0; i < density.values().size(); ++i) {
            density.values()(i) = -density.values()(i);
        }
    };
    if (later == one_sign) {
        negate(one);
    }
    if (later == two_sign) {
        negate(two);
    }
    Observed<R> result;
    const auto observe = [&](std::size_t check, Index dimension, const std::optional<R>& lowest,
                             const R& scale) {
        const R defect = eigenvalue_defect<R>(lowest, scale);
        const R ratio = defect / condition_unit<R>(dimension, determinants, one.orbitals());
        result.defect[check] = math::max(result.defect[check], defect);
        result.ratio[check] = math::max(result.ratio[check], ratio);
        result.dimension[check] = std::max(result.dimension[check], dimension);
        visit(check, dimension, defect);
    };
    const bool border_only =
        later == doubled || later == halved || later == dropped || later == border_sign;
    const R squared_norm(later == constant ? 0 : 1);
    if (!border_only) {
        for (const auto& block : rdm::condition_blocks(rdm::Condition::t1, one.labels())) {
            auto matrix = rdm::condition_matrix(block, one, two, squared_norm);
            const R scale = scale_of<R>(std::as_const(matrix).view(), block.dimension);
            observe(0, block.dimension, rdm::lowest_eigenvalue<R>(matrix.view()), scale);
        }
    }
    if (later == constant) {
        return result;
    }
    for (const auto& block : rdm::condition_blocks(rdm::Condition::t2_prime, one.labels())) {
        auto matrix = rdm::condition_matrix(block, one, two, squared_norm);
        const Index inner = block.dimension - block.border;
        if (border_only) {
            const R factor = later == doubled  ? R(2)
                             : later == halved ? R(1) / R(2)
                                               : R(later == dropped ? 0 : -1);
            for (Index j = inner; j < block.dimension; ++j) {
                for (Index i = 0; i < inner; ++i) {
                    matrix(i, j) = matrix(j, i) = matrix(i, j) * factor;
                }
            }
        }
        const R whole = scale_of<R>(std::as_const(matrix).view(), block.dimension);
        if (border_only) {
            observe(2, block.dimension, rdm::lowest_eigenvalue<R>(matrix.view()), whole);
            continue;
        }
        const R leading = inner == 0 ? R(1) : scale_of<R>(std::as_const(matrix).view(), inner);
        const auto lowest = rdm::lowest_t2_eigenvalues<R>(block, matrix.view());
        if (inner > 0) {
            observe(1, inner, lowest.t2, leading);
        }
        observe(2, block.dimension, lowest.t2_prime, whole);
    }
    return result;
}

template <RealScalar R> std::optional<R> condition_limit(const Strings& strings, Index dimension) {
    return rdm::rounding_limit<R>(RoundingCheck::three_index_eigenvalue, 2,
                                  strings.space.dimension(), strings.alpha.orbital_count(),
                                  {strings.alpha.electrons(), strings.beta.electrons()}, R(1),
                                  dimension);
}

template <RealScalar R> void clean(const Item& item, const char* type, bool print) {
    const Strings strings(item);
    check_regime(item, strings.space.dimension());
    for (const bool decaying : {false, true}) {
        const auto column = planned_vector<R>(strings.space, decaying);
        auto one = reduced_density<R>(strings.space, column.view(), 1);
        auto two = reduced_density<R>(strings.space, column.view(), 2);
        const auto headroom = [&](std::size_t check, Index dimension, const R& defect) {
            const auto limit = condition_limit<R>(strings, dimension);
            if (!print && limit && !(R(8) * defect < *limit)) {
                throw std::runtime_error(std::string(type) + ' ' + item.name + ' ' +
                                         condition_names[check] +
                                         ": the headroom is lost: " + short_text(defect));
            }
        };
        const auto observed =
            measure<R>(one, two, strings.space.dimension(), Later::none, headroom);
        for (std::size_t c = 0; print && c < 3; ++c) {
            std::cout << "clean " << type << " R" << item.regime << ' ' << item.name
                      << (decaying ? " decaying " : " flat ") << condition_names[c] << ' '
                      << short_text(observed.defect[c]) << " d=" << observed.dimension[c]
                      << " units=" << short_text(observed.ratio[c]) << std::endl;
        }
    }
}

// The builder of the faults without a fault equals the library.
template <RealScalar R>
void same_matrices(const rdm::DensityMatrix<R>& built, const rdm::DensityMatrix<R>& library) {
    const R allowance = R(1000) * scalar_traits<R>::epsilon();
    for (Index i = 0; i < library.values().size(); ++i) {
        if (!(math::abs<R>(built.values()(i) - library.values()(i)) <= allowance)) {
            throw std::runtime_error("the builder of the faults differs from the library");
        }
    }
}

template <RealScalar R> rdm::DensityMatrix<R> copy(const rdm::DensityMatrix<R>& source) {
    rdm::DensityMatrix<R> result(source.order(), source.orbitals(), source.electrons(),
                                 source.labels());
    for (Index i = 0; i < source.values().size(); ++i) {
        result.values()(i) = source.values()(i);
    }
    return result;
}

template <RealScalar R> void compare_faults(const Item& item, bool print) {
    const Strings strings(item);
    check_regime(item, strings.space.dimension());
    const auto patterns = determinants(strings.space);
    for (const bool decaying : {false, true}) {
        const auto column = planned_vector<R>(strings.space, decaying);
        std::vector<R> values;
        for (Index i = 0; i < column.size(); ++i) {
            values.push_back(column(i));
        }
        const auto sound_one = faulty<R>(strings.space, patterns, values, 1, {});
        const auto sound_two = faulty<R>(strings.space, patterns, values, 2, {});
        same_matrices(sound_one, reduced_density<R>(strings.space, column.view(), 1));
        same_matrices(sound_two, reduced_density<R>(strings.space, column.view(), 2));
        for (const ConditionFault& named : condition_faults()) {
            const bool built = named.fault.alpha_parity || named.fault.beta_parity;
            auto one = built ? faulty<R>(strings.space, patterns, values, 1, named.fault)
                             : copy(sound_one);
            auto two = built ? faulty<R>(strings.space, patterns, values, 2, named.fault)
                             : copy(sound_two);
            const auto observed = measure<R>(one, two, strings.space.dimension(), named.later,
                                             [](std::size_t, Index, const R&) {});
            for (std::size_t c = 0; c < 3; ++c) {
                if (observed.dimension[c] == 0) {
                    continue; // not formed for this fault
                }
                const R& defect = observed.defect[c];
                const bool visible = !(R(1000000000) * defect < R(1));
                if (print) {
                    std::cout << "fault R" << item.regime << ' ' << item.name
                              << (decaying ? " decaying " : " flat ") << named.name << ' '
                              << condition_names[c] << ' ' << (visible ? "" : "unseen ")
                              << (named.relevant[c] ? "" : "other ") << short_text(defect)
                              << std::endl;
                    continue;
                }
                if (named.later >= Later::halved && visible) {
                    throw std::runtime_error(item.name + ' ' + named.name +
                                             ": an eigenvalue sees the border");
                }
                if (!visible || !named.relevant[c]) {
                    continue;
                }
                const auto detected = [&]<RealScalar Tested>() {
                    const auto limit = condition_limit<Tested>(strings, observed.dimension[c]);
                    if (limit && !(Tested(4) * *limit <= Tested(defect))) {
                        throw std::runtime_error(item.name + ' ' + named.name + ' ' +
                                                 condition_names[c] + ": the margin is lost");
                    }
                };
                detected.template operator()<Binary32>();
                detected.template operator()<Binary64>();
            }
        }
    }
}

// ---- The transition trace ----

template <RealScalar R> using SpinBlocks = std::array<linalg::Matrix<R>, 2>;

using Positions = std::unordered_map<Pattern, Index>;

Positions positions_of(const std::vector<Pattern>& patterns) {
    Positions positions;
    positions.reserve(patterns.size());
    for (std::size_t i = 0; i < patterns.size(); ++i) {
        positions.emplace(patterns[i], static_cast<Index>(i));
    }
    return positions;
}

// <a_P bra | a_Q ket> determinant by determinant, with planned faults.
template <RealScalar R>
SpinBlocks<R> reference_transition(const ActiveOrbitals& orbitals, const Positions& bra_positions,
                                   const linalg::Vector<R>& bra,
                                   const std::vector<Pattern>& ket_patterns,
                                   const linalg::Vector<R>& ket, const Fault& fault) {
    const Index n = std::ssize(orbitals.classes);
    const Pattern spin_mask = (Pattern{1} << n) - 1;
    SpinBlocks<R> blocks{linalg::Matrix<R>(n, n), linalg::Matrix<R>(n, n)};
    for (Index p = 0; p < n; ++p) {
        for (Index q = 0; q < n; ++q) {
            blocks[0](p, q) = blocks[1](p, q) = R(0);
        }
    }
    Pattern closed = 0;
    for (Index p = 0; p < n; ++p) {
        if (orbitals.classes[static_cast<std::size_t>(p)] == OrbitalClass::closed) {
            closed |= (Pattern{1} << p) | (Pattern{1} << (n + p));
        }
    }
    // The electrons before an orbital, or those of the other spin only.
    const auto odd = [&](Pattern pattern, Index orbital) {
        Pattern before = pattern & ((Pattern{1} << orbital) - 1);
        if (orbital < n ? fault.alpha_parity : fault.beta_parity) {
            before &= orbital < n ? ~spin_mask : spin_mask;
        }
        return std::popcount(before) % 2 != 0;
    };
    for (std::size_t d = 0; d < ket_patterns.size(); ++d) {
        for (Index column = 0; column < 2 * n; ++column) {
            if ((ket_patterns[d] >> column & 1) == 0) {
                continue;
            }
            const Index q = column % n, spin = column / n;
            const Pattern remaining = ket_patterns[d] ^ (Pattern{1} << column);
            if ((fault.closed_holes && std::popcount(closed & ~remaining) > 2) ||
                (fault.half_columns && 2 * q >= n) ||
                (fault.omitted_label &&
                 orbitals.labels[static_cast<std::size_t>(q)] == orbitals.label_order.back())) {
                continue;
            }
            if (fault.half_rows) {
                std::vector<Index> occupied;
                for (Index p = 0; p < n; ++p) {
                    if ((remaining >> (n + p) & 1) != 0) {
                        occupied.push_back(p);
                    }
                }
                if (2 * colexicographic_rank(occupied) >= binomial(n, std::ssize(occupied))) {
                    continue;
                }
            }
            for (Index p = 0; p < n; ++p) {
                const Index row = p + spin * n;
                if ((remaining >> row & 1) != 0) {
                    continue;
                }
                const auto found = bra_positions.find(remaining | (Pattern{1} << row));
                if (found == bra_positions.end()) {
                    continue;
                }
                const R term = bra(found->second) * ket(static_cast<Index>(d));
                R& element = blocks[static_cast<std::size_t>(spin)](p, q);
                element += odd(remaining, row) == odd(remaining, column) ? term : R(-term);
            }
        }
    }
    return blocks;
}

// The larger defect of the two traces.
template <RealScalar R>
R trace_defect(const R& alpha, const R& beta, const rdm::Electrons& electrons, const R& overlap) {
    finite<R>(alpha, "a transition trace");
    finite<R>(beta, "a transition trace");
    finite<R>(overlap, "an overlap");
    return math::max(math::abs<R>(alpha - math::from_integer<R>(electrons.alpha) * overlap),
                     math::abs<R>(beta - math::from_integer<R>(electrons.beta) * overlap));
}

template <RealScalar R> R block_sum(const linalg::Matrix<R>& matrix) {
    R sum(0);
    for (Index p = 0; p < matrix.rows(); ++p) {
        sum += matrix(p, p);
    }
    return sum;
}

template <RealScalar R> R inner_product(const linalg::Vector<R>& x, const linalg::Vector<R>& y) {
    R sum(0);
    for (Index i = 0; i < x.size(); ++i) {
        sum += x(i) * y(i);
    }
    return sum;
}

// `flat` in reversed order, projected and normalized in this type.
template <RealScalar R> linalg::Vector<R> orthogonal_vector(const linalg::Vector<R>& flat) {
    const Index size = flat.size();
    linalg::Vector<R> result(size);
    for (Index i = 0; i < size; ++i) {
        result(i) = flat(size - 1 - i);
    }
    const R factor = inner_product(flat, result);
    for (Index i = 0; i < size; ++i) {
        result(i) -= factor * flat(i);
    }
    const R norm = math::sqrt(inner_product(result, result));
    for (Index i = 0; i < size; ++i) {
        result(i) /= norm;
    }
    return result;
}

// The spaces and states of one case, and `action(pair name, ket, overlap)` for its pairs.
template <RealScalar R> struct Pairs {
    Strings bra, ket;
    std::vector<Pattern> bra_patterns, ket_patterns;
    Positions bra_positions;
    linalg::Vector<R> flat;
    Index determinants_;
    bool cisd_ket;

    explicit Pairs(const PairItem& item)
        : bra(item.bra), ket(ket_item(item)), bra_patterns(determinants(bra.space)),
          ket_patterns(determinants(ket.space)), bra_positions(positions_of(bra_patterns)),
          flat(planned_vector<R>(bra.space, false)),
          determinants_(std::max(bra.space.dimension(), ket.space.dimension())),
          cisd_ket(item.cisd_ket) {
        check_regime(item.bra, determinants_);
    }
    static Item ket_item(const PairItem& item) {
        Item result = item.bra;
        if (item.cisd_ket) {
            result.model = Model::cisd;
        }
        return result;
    }
    rdm::Electrons electrons() const { return {bra.alpha.electrons(), bra.beta.electrons()}; }
    R overlap(const linalg::Vector<R>& state) const {
        R sum(0);
        for (std::size_t i = 0; i < ket_patterns.size(); ++i) {
            const auto found = bra_positions.find(ket_patterns[i]);
            if (found != bra_positions.end()) {
                sum += flat(found->second) * state(static_cast<Index>(i));
            }
        }
        return sum;
    }
    template <typename Action> void each(Action action) const {
        const auto run = [&](const char* name, const linalg::Vector<R>& state) {
            action(name, state, overlap(state));
        };
        if (cisd_ket) {
            run("models", planned_vector<R>(ket.space, false));
        } else {
            run("decaying", planned_vector<R>(ket.space, true));
            run("orthogonal", orthogonal_vector(flat));
        }
    }
};

template <RealScalar R, typename Problem> std::optional<R> trace_limit(const Problem& pairs) {
    return transition_trace_limit<R>(pairs.bra.space, pairs.ket.space);
}

template <RealScalar R> void clean_pairs(const PairItem& item, const char* type, bool print) {
    const Pairs<R> pairs(item);
    const auto electrons = pairs.electrons();
    pairs.each([&](const char* name, const linalg::Vector<R>& state, const R& overlap) {
        const auto matrix = transition_density<R>(pairs.bra.space, pairs.flat.view(),
                                                  pairs.ket.space, state.view());
        const R defect = trace_defect<R>(matrix.trace(rdm::Spin::alpha),
                                         matrix.trace(rdm::Spin::beta), electrons, overlap);
        const R unit = R(32) * scalar_traits<R>::epsilon() *
                       math::sqrt(math::from_integer<R>(pairs.determinants_)) *
                       math::from_integer<R>(pairs.bra.alpha.orbital_count()) *
                       math::from_integer<R>(electrons.alpha + electrons.beta);
        if (print) {
            std::cout << "clean " << type << " R" << item.bra.regime << ' ' << item.bra.name << ' '
                      << name << " transition " << short_text(defect)
                      << " units=" << short_text(R(defect / unit))
                      << " overlap=" << short_text(overlap) << std::endl;
            return;
        }
        const auto limit = trace_limit<R>(pairs);
        if (limit && !(R(8) * defect < *limit)) {
            throw std::runtime_error(std::string(type) + ' ' + item.bra.name + ' ' + name +
                                     ": the headroom is lost: " + short_text(defect));
        }
    });
}

enum class PairFault { none, offset, bra_twice, exchanged, spins };

struct NamedPairFault {
    const char* name;
    Fault fault;
    PairFault later;
    bool relevant;
};

std::vector<NamedPairFault> pair_faults() {
    using enum PairFault;
    return {{"parity-alpha", {.alpha_parity = true}, none, false},
            {"parity-beta", {.beta_parity = true}, none, false},
            {"exchanged", {}, exchanged, false},
            {"model-rule", {.closed_holes = true}, none, true},
            {"offset", {}, offset, true},
            {"rows", {.half_rows = true}, none, true},
            {"columns", {.half_columns = true}, none, true},
            {"label", {.omitted_label = true}, none, true},
            {"bra-twice", {}, bra_twice, true},
            {"spins", {}, spins, true}};
}

template <RealScalar R> void compare_pair_faults(const PairItem& item, bool print) {
    const Pairs<R> pairs(item);
    const auto electrons = pairs.electrons();
    const auto& active = pairs.bra.alpha.orbitals();
    pairs.each([&](const char* name, const linalg::Vector<R>& state, const R& overlap) {
        const auto build = [&](const Fault& fault) {
            return reference_transition<R>(active, pairs.bra_positions, pairs.flat,
                                           pairs.ket_patterns, state, fault);
        };
        const auto sound = build({});
        const auto library = transition_density<R>(pairs.bra.space, pairs.flat.view(),
                                                   pairs.ket.space, state.view());
        for (const auto spin : {rdm::Spin::alpha, rdm::Spin::beta}) {
            for (Index q = 0; q < sound[0].rows(); ++q) {
                for (Index p = 0; p < sound[0].rows(); ++p) {
                    const R built = sound[spin == rdm::Spin::alpha ? 0 : 1](p, q);
                    if (!(math::abs<R>(built - library.block(spin)(p, q)) <=
                          R(1000) * scalar_traits<R>::epsilon())) {
                        throw std::runtime_error(item.bra.name +
                                                 ": the builder of the faults differs");
                    }
                }
            }
        }
        for (const NamedPairFault& named : pair_faults()) {
            // Without closed orbitals the model rule drops nothing, and equal
            // populations have equal traces.
            if ((named.fault.closed_holes && !pairs.bra.alpha.truncated()) ||
                (named.later == PairFault::spins && electrons.alpha == electrons.beta)) {
                continue;
            }
            SpinBlocks<R> blocks =
                named.later == PairFault::bra_twice
                    ? reference_transition<R>(active, pairs.bra_positions, pairs.flat,
                                              pairs.bra_patterns, pairs.flat, {})
                    : build(named.fault);
            if (named.later == PairFault::spins) {
                std::swap(blocks[0], blocks[1]);
            }
            for (auto& block : blocks) {
                const Index n = block.rows();
                if (named.later == PairFault::offset) {
                    for (Index i = 0; i + 1 < n * n; ++i) {
                        block(i % n, i / n) = block((i + 1) % n, (i + 1) / n);
                    }
                    block(n - 1, n - 1) = R(0);
                }
                if (named.later == PairFault::exchanged) {
                    for (Index q = 0; q < n; ++q) {
                        for (Index p = 0; p < q; ++p) {
                            std::swap(block(p, q), block(q, p));
                        }
                    }
                }
            }
            const R defect =
                trace_defect<R>(block_sum(blocks[0]), block_sum(blocks[1]), electrons, overlap);
            const bool visible = !(R(1000000000) * defect < R(1));
            if (print) {
                std::cout << "fault R" << item.bra.regime << ' ' << item.bra.name << ' ' << name
                          << ' ' << named.name << " transition " << (visible ? "" : "unseen ")
                          << (named.relevant ? "" : "other ") << short_text(defect) << std::endl;
                continue;
            }
            if (!named.relevant && visible) {
                throw std::runtime_error(item.bra.name + ' ' + named.name +
                                         ": the trace sees a fault that keeps it");
            }
            if (!visible || !named.relevant) {
                continue;
            }
            const auto detected = [&]<RealScalar Tested>() {
                const auto limit = trace_limit<Tested>(pairs);
                if (limit && !(Tested(4) * *limit <= Tested(defect))) {
                    throw std::runtime_error(item.bra.name + ' ' + name + ' ' + named.name +
                                             ": the margin is lost");
                }
            };
            detected.template operator()<Binary32>();
            detected.template operator()<Binary64>();
        }
    });
}

template <typename Action> void each_type(std::string_view type, Action action) {
    const auto wanted = [&](std::string_view name) { return type.empty() || type == name; };
    if (wanted("binary32")) {
        action.template operator()<Binary32>("binary32");
    }
    if (wanted("binary64")) {
        action.template operator()<Binary64>("binary64");
    }
#if defined(MAHOQC_ENABLE_BINARY128)
    if (wanted("binary128")) {
        action.template operator()<Binary128>("binary128");
    }
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (wanted("mpfr")) {
        action.template operator()<MultiPrecision>("mpfr");
    }
#endif
}

} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        if (argc != 1 && argc != 3) {
            throw std::runtime_error("usage: calibrate_ci_states [TYPE|faults CASE]");
        }
        const bool print = argc == 3;
        const std::string_view type = print ? argv[1] : "";
        const std::string_view name = print ? argv[2] : "";
        // Without arguments a short time counts; the records have the rest.
        constexpr std::string_view short_list[]{"fci-4", "fci-6-labels", "cisd-7-labels"};
        bool found = false;
        for (const Item& item : condition_items()) {
            if (print ? item.name != name
                      : std::ranges::find(short_list, item.name) == std::end(short_list)) {
                continue;
            }
            found = true;
            if (!print || type == "faults") {
                compare_faults<Binary64>(item, print);
            }
            each_type(type, [&]<RealScalar R>(const char* text) {
                // Emulated arithmetic: one case in MPFR and two in binary128.
                const Index digits = scalar_traits<R>::precision();
                if (!print && ((digits > 53 && item.name == "cisd-7-labels") ||
                               (digits > 113 && item.name != "fci-4"))) {
                    return;
                }
                clean<R>(item, text, print);
            });
        }
        for (const PairItem& item : pair_items()) {
            if (print ? item.bra.name != name : item.bra.regime > 2) {
                continue;
            }
            found = true;
            if (!print || type == "faults") {
                compare_pair_faults<Binary64>(item, print);
            }
            each_type(type,
                      [&]<RealScalar R>(const char* text) { clean_pairs<R>(item, text, print); });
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

// M8 part D: the memory charges of transition matrices, of the retained columns and
// of the eigenvalue step against what is allocated (docs/design/rdm.md, "Memory").
// This program replaces the global allocation functions, so it is a test of its own.

#include "counting_allocator.hpp"

#include "condition_rows.hpp"

#include "mahoqc/ci/density.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/rdm/conditions.hpp"
#include "mahoqc/rdm/derived.hpp"

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

using namespace mahoqc;
using namespace mahoqc::ci;

constexpr Index largest = std::numeric_limits<Index>::max();
constexpr rdm::Condition conditions[]{rdm::Condition::p,  rdm::Condition::q,
                                      rdm::Condition::g,  rdm::Condition::t1,
                                      rdm::Condition::t2, rdm::Condition::t2_prime};

void require(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename Action> void refuses(ErrorKind kind, Action&& action, const std::string& what) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == kind, what + ": kind of " + error.what());
        return;
    }
    throw std::runtime_error(what + ": not refused");
}

struct Shape {
    std::string_view name;
    Index orbitals;
    rdm::Electrons electrons;
    Index labels; // of the catalogue; the orbitals take them in turn
};

constexpr Shape shapes[]{
    {"plain", 4, {2, 2}, 1},
    {"labels", 6, {3, 2}, 4},
    {"one-spin", 5, {3, 0}, 2},
    {"empty", 3, {0, 0}, 2},
};
// More than 1024 rows and 256 columns: both constants of the construction decide.
constexpr Shape large[]{{"chunk", 18, {1, 5}, 2}, {"tile", 300, {1, 1}, 1}};

ActiveOrbitals orbitals_of(const Shape& shape) {
    ActiveOrbitals orbitals;
    for (Index p = 0; p < shape.orbitals; ++p) {
        orbitals.classes.push_back(OrbitalClass::active);
        orbitals.labels.push_back(static_cast<LabelCode>(p % shape.labels));
    }
    for (Index label = 0; label < shape.labels; ++label) {
        orbitals.label_order.push_back(static_cast<LabelCode>(label));
    }
    return orbitals;
}

template <RealScalar R> linalg::Vector<R> column_of(const CiSpace& space, Index shift) {
    linalg::Vector<R> column(space.dimension());
    for (Index i = 0; i < column.size(); ++i) {
        column(i) = math::from_integer<R>((i * 7 + shift) % 11 - 5) / R(8);
    }
    return column;
}

// What is live above a starting point. The MPFR kernels use local scalars, which
// the charges leave out: 256 bytes hold for 256 bits, the only precision here. The
// eigensolver of MPLAPACK has further ones. `solver` allows 2048 for a whole step:
// in the shapes of this test, at 256 bits, a step was at most 1488 bytes above its
// charge, which has some slack. The solver alone needs more, and both grow with the
// precision (docs/verification/rdm.md, "Corrections of part D after the review").
template <RealScalar R> struct Meter {
    static constexpr bool multiple = !std::is_trivially_copyable_v<R>;
    static constexpr Index fixed = multiple ? 256 : 0;
    static constexpr Index solver = multiple ? 2048 : 0;
    std::string name;
    Index before = static_cast<Index>(live);
    explicit Meter(std::string text) : name(std::move(text)) { most = live; }
    [[nodiscard]] Index used() const { return static_cast<Index>(most) - before; }
    [[nodiscard]] Index kept() const { return static_cast<Index>(live) - before; }
    void within(Index measured, Index charged, const char* what, Index allowance = fixed) const {
        std::cout << name << ' ' << what << ": " << measured << " of " << charged << '\n';
        require(measured <= charged + allowance, name + ": more than the charge of the " + what);
    }
};

// The most bytes live over consecutive intervals. `most` is set again for each, so
// that each has its own peak; the earlier ones are kept here. Nothing in it
// allocates, and its user keeps names and messages out of the intervals.
class Intervals {
  public:
    Intervals() { most = live; }
    void next() {
        highest_ = std::max(highest_, most);
        begin_ = live;
        most = live;
    }
    // Of the present interval, above its beginning.
    [[nodiscard]] Index used() const { return static_cast<Index>(most - begin_); }
    [[nodiscard]] Index kept() const { return static_cast<Index>(live - begin_); }
    // Of all intervals, above the beginning of the first.
    [[nodiscard]] Index total() const {
        return static_cast<Index>(std::max(highest_, most) - start_);
    }

  private:
    std::size_t start_ = live, begin_ = live, highest_ = live;
};

// A peak before the last interval is not lost, and what is retained counts.
void earlier_peak() {
    Intervals intervals;
    void* const retained = take(512);
    give(take(4096));
    const Index first = intervals.used(), kept = intervals.kept();
    intervals.next();
    give(take(64));
    const Index last = intervals.used(), all = intervals.total();
    give(retained);
    require(first == 4608 && kept == 512 && last == 64, "peaks of two intervals");
    require(all == 4608, "the peak of an earlier interval is lost");
}

void require_limit(Index peak, const std::string& name) {
    require_density_memory(peak, peak);
    try {
        require_density_memory(peak, peak - 1);
    } catch (const Error& error) {
        require(error.kind() == ErrorKind::invalid_input && error.location() == "ci.memory_mib" &&
                    error.what() == "Density matrices need " + std::to_string(peak) +
                                        " bytes with " + std::to_string(peak - 1) + " remaining",
                name + ": the refusal");
        return;
    }
    throw std::runtime_error(name + ": one byte less is accepted");
}

template <RealScalar R> void transitions(const Shape& shape, const std::string& type) {
    const auto orbitals = orbitals_of(shape);
    const StringSpace alpha(orbitals, shape.electrons.alpha), beta(orbitals, shape.electrons.beta);
    const Index twice = shape.electrons.alpha > shape.electrons.beta
                            ? shape.electrons.alpha - shape.electrons.beta
                            : shape.electrons.beta - shape.electrons.alpha;
    const auto charge = transition_charge<R>(shape.orbitals, shape.electrons, shape.labels);
    const Index squares = 2 * shape.orbitals * shape.orbitals * rdm::scalar_bytes<R>();
    require(charge.peak == charge.matrices + charge.construction &&
                charge.matrices == squares + Index{sizeof(rdm::TransitionMatrix<R>)},
            type + ": parts of the pair peak");
    require_limit(charge.peak, type + ": pair");
    for (Index label = 0; label < std::min<Index>(shape.labels, 2); ++label) {
        const CiSpace bra_space(alpha, beta, Model::fci, twice, 0);
        const CiSpace ket_space(alpha, beta, Model::fci, twice, static_cast<LabelCode>(label));
        const auto bra = column_of<R>(bra_space, 1), ket = column_of<R>(ket_space, 4);
        Meter<R> meter(type + ' ' + std::string(shape.name) + " pair " + std::to_string(label));
        const auto matrix = transition_density<R>(bra_space, bra.view(), ket_space, ket.view());
        const Index used = meter.used(), kept = meter.kept();
        meter.within(used, charge.peak, "peak");
        meter.within(kept, charge.matrices, "matrices");
        // The charge is not far above: the scalars of both chunks are in it.
        if (shape.name == "chunk" || shape.name == "tile") {
            require(2 * used > charge.peak, meter.name + ": a charge far too large");
        }
    }
}

template <RealScalar R> void states(const Shape& shape, const std::string& type) {
    const auto orbitals = orbitals_of(shape);
    const StringSpace alpha(orbitals, shape.electrons.alpha), beta(orbitals, shape.electrons.beta);
    const Index twice = shape.electrons.alpha - shape.electrons.beta;
    const CiSpace space(alpha, beta, Model::fci, twice, 0);
    const auto column = column_of<R>(space, 1);
    for (const Index max_order : {1, 2}) {
        const bool three_index = max_order >= 2;
        const auto charge = state_charge<R>(orbitals, shape.electrons, max_order, three_index);
        const auto& density = charge.density;
        const auto& eigen = charge.eigenvalues;
        require(charge.peak == density.matrices + density.spin_sums + eigen.natural_orbitals +
                                   std::max({density.construction, density.derived,
                                             eigen.natural_step, eigen.condition_step}),
                type + ": parts of the state peak");
        require((eigen.condition_step == 0) == !three_index &&
                    state_charge<R>(orbitals, shape.electrons, max_order, false).peak <=
                        charge.peak,
                type + ": the charge without T1 and T2");
        require_limit(charge.peak, type + ": state");
        const std::string name =
            type + ' ' + std::string(shape.name) + " state " + std::to_string(max_order);
        // Everything is measured first; names, messages and output come after it.
        Intervals intervals;
        const auto densities = reduced_densities<R>(space, column.view(), max_order, charge.peak);
        const auto one = rdm::spin_sum_one(densities[0]);
        linalg::Tensor4<R> two;
        if (max_order >= 2) {
            two = rdm::spin_sum_two(densities[1]);
        }
        const Index building = intervals.used(), matrices = intervals.kept();
        intervals.next();
        const auto natural = rdm::natural_orbitals<R>(one.view(), orbitals.labels);
        const Index natural_used = intervals.used(), natural_kept = intervals.kept();
        Index decisive = 0, dimension = 0;
        if (three_index) {
            for (const auto condition : conditions) {
                intervals.next();
                for (const auto& block : rdm::condition_blocks(condition, orbitals.labels)) {
                    auto matrix = rdm::condition_matrix(block, densities[0], densities[1], R(1));
                    if (condition == rdm::Condition::t2_prime) {
                        static_cast<void>(rdm::lowest_t2_eigenvalues<R>(block, matrix.view()));
                    } else {
                        static_cast<void>(rdm::lowest_eigenvalue<R>(matrix.view()));
                    }
                    dimension = std::max(dimension, block.dimension);
                }
                decisive = std::max(decisive, intervals.used());
            }
        }
        const Index all = intervals.total();

        const Meter<R> report(name);
        report.within(building, density.peak, "construction and spin sums");
        report.within(natural_kept, eigen.natural_orbitals, "natural orbitals");
        report.within(natural_used, eigen.natural_orbitals + eigen.natural_step, "natural step",
                      Meter<R>::solver);
        if (three_index) {
            report.within(decisive, eigen.condition_step, "condition step", Meter<R>::solver);
            require(eigen.condition_step >= dimension * dimension * rdm::scalar_bytes<R>() &&
                        3 * decisive > eigen.condition_step,
                    name + ": size of the condition step");
        }
        // The peak is over all of these intervals, with what is retained in each.
        require(all == std::max(
                           {building, matrices + natural_used, matrices + natural_kept + decisive}),
                name + ": the peak misses an interval");
        report.within(all, charge.peak, "peak", Meter<R>::solver);
    }
}

// Blocks of 30 and 10 orbitals. The peak alone cannot show every part of the
// charge: the orbitals of all labels are charged with the step, and those of the
// block at work are not there yet. So both parts are compared by value as well.
template <RealScalar R> void natural_step(const std::string& type) {
    std::vector<LabelCode> labels(40, 0);
    std::fill(labels.begin() + 30, labels.end(), LabelCode{1});
    linalg::Matrix<R> one(40, 40);
    for (Index p = 0; p < 40; ++p) {
        one(p, p) = math::from_integer<R>(p % 7) / R(8);
        if (p % 30 != 0) {
            one(p, p - 1) = one(p - 1, p) = R(1) / R(4);
        }
    }
    const auto charge = rdm::eigenvalue_charge<R>(labels, 1, false);
    // Lists that grow count three times: the entries and their orbital numbers.
    const Index scalar = rdm::scalar_bytes<R>();
    Index retained = 2 * 3 * Index{sizeof(rdm::NaturalOrbitals<R>)}, step = 0;
    for (const Index m : {30, 10}) {
        const Index coefficients = m * m, occupations = m;
        retained += 3 * m * Index{sizeof(Index)} + (coefficients + occupations) * scalar;
        // Block, eigenvalues, the one scalar of the query and the workspace.
        const Index solver = m * m + m + 1 + linalg::symmetric_eigen_workspace<R>(m);
        step = std::max(step, std::ssize(labels) * Index{sizeof(LabelCode)} + solver * scalar);
    }
    require(charge.natural_orbitals == retained, type + ": charge of the natural orbitals");
    require(charge.natural_step == step, type + ": charge of the natural step");
    Meter<R> meter(type + " two labels");
    const auto natural = rdm::natural_orbitals<R>(std::as_const(one).view(), labels);
    const Index used = meter.used(), kept = meter.kept();
    require(natural.size() == 2, type + ": natural orbitals of two labels");
    meter.within(kept, charge.natural_orbitals, "natural orbitals");
    meter.within(used, charge.natural_orbitals + charge.natural_step, "natural step",
                 Meter<R>::solver);
}

// One electron, so one spin contributes and a pair has the step of one state with
// a second chunk and a second list of columns, three numbers each.
template <RealScalar R> void pair_step(const std::string& type) {
    constexpr Index n = 40;
    constexpr rdm::Electrons electrons{1, 0};
    const auto steps = density_steps(n, electrons, 1);
    require(steps.size() == 1 && steps[0].chunk == n && steps[0].tile == n * n,
            type + ": step of one electron");
    // The strings do not depend on the type. The charge grows by all scalars from
    // binary32 on, so the scalars and not the building of the strings decide.
    const auto charge = [&]<typename S>(std::type_identity<S>) {
        return density_charge<S>(n, electrons, 1, 1).construction;
    };
    const Index narrow = charge(std::type_identity<Binary32>{});
    const Index wide = charge(std::type_identity<Binary64>{});
    const Index single = charge(std::type_identity<R>{});
    const Index scalar = rdm::scalar_bytes<R>(), least = rdm::scalar_bytes<Binary32>();
    require(wide - narrow == (n + n * n) * (rdm::scalar_bytes<Binary64>() - least) &&
                single - narrow == (n + n * n) * (scalar - least),
            type + ": the scalars do not decide the step of one state");
    require(transition_charge<R>(n, electrons, 1).construction ==
                single + n * scalar + 3 * n * Index{sizeof(Index)},
            type + ": charge of the step of a pair");
}

// At order 4 the partial trace of the matrix of order 4 can be the largest step.
// Eight orbitals leave room for a LAPACK library with another workspace. Only sizes
// are computed.
void partial_trace_decides() {
    const auto orbitals = orbitals_of({"order-4", 8, {0, 0}, 1});
    const auto charge = state_charge<Binary64>(orbitals, {0, 0}, 4, false);
    const auto& density = charge.density;
    const auto& eigen = charge.eigenvalues;
    require(density.derived > density.construction && density.derived > eigen.natural_step &&
                density.derived > eigen.condition_step && eigen.condition_step > 0,
            "the partial trace is not the largest step");
    require(charge.peak ==
                density.matrices + density.spin_sums + eigen.natural_orbitals + density.derived,
            "the state peak with the partial trace");
}

template <RealScalar R> void columns(const std::string& type) {
    const LabelColumns labels[]{{40, 3}, {25, 0}, {0, 0}, {31, 7}};
    const auto charge = retained_columns<R>(labels);
    const Index scalar = rdm::scalar_bytes<R>();
    require(charge == std::vector<Index>{0, 120 * scalar, 120 * scalar, 120 * scalar, 337 * scalar},
            type + ": retained columns");
    require(retained_columns<R>({}) == std::vector<Index>{0}, type + ": no label");
    std::vector<linalg::Matrix<R>> kept;
    kept.reserve(4);
    Meter<R> meter(type + " columns");
    for (std::size_t l = 0; l < 4; ++l) {
        const Index before = meter.kept();
        require(before == charge[l], type + ": bytes of the columns");
        kept.emplace_back(labels[l].determinants, labels[l].roots);
    }
    const Index all = meter.kept();
    require(all == charge[4], type + ": bytes of all columns");
}

// The blocks counted for the charge are those of the row lists.
void counted_blocks() {
    const std::vector<std::vector<LabelCode>> lists{{},
                                                    {0},
                                                    {3},
                                                    {0, 0},
                                                    {0, 1},
                                                    {0, 0, 0, 0},
                                                    {0, 1, 2, 3},
                                                    {5, 5, 1, 0, 1, 7},
                                                    {0, 0, 1, 1, 2}};
    Index borders = 0;
    for (const auto& labels : lists) {
        for (const auto condition : conditions) {
            const auto counted = rdm::detail::counted_condition_blocks(condition, labels);
            const auto listed = rdm::condition_blocks(condition, labels);
            require(counted.size() == listed.size(), "number of counted blocks");
            for (std::size_t i = 0; i < counted.size(); ++i) {
                const auto &a = counted[i], &b = listed[i];
                require(a.condition == b.condition && a.removed_alpha == b.removed_alpha &&
                            a.removed_beta == b.removed_beta && a.label == b.label &&
                            a.dimension == b.dimension && a.border == b.border,
                        "a counted block");
                borders += a.border;
            }
        }
    }
    require(borders > 0, "border rows");
}

void invalid_arguments() {
    const auto pair = [](Index n, rdm::Electrons electrons, Index labels) {
        return [=] { static_cast<void>(transition_charge<Binary64>(n, electrons, labels)); };
    };
    const auto kept = [](std::vector<LabelColumns> labels) {
        return [labels] { static_cast<void>(retained_columns<Binary64>(labels)); };
    };
    const auto eigen = [](std::vector<LabelCode> labels, Index order, bool three_index) {
        return [=] {
            static_cast<void>(rdm::eigenvalue_charge<Binary64>(labels, order, three_index));
        };
    };
    const auto internal = ErrorKind::internal_error, range = ErrorKind::unsupported;
    refuses(internal, pair(4, {2, 2}, 0), "no label");
    refuses(internal, pair(-1, {0, 0}, 1), "negative orbitals");
    refuses(internal, pair(4, {5, 0}, 1), "too many electrons");
    refuses(internal, pair(4, {0, -1}, 1), "negative electrons");
    refuses(range, pair(largest, {0, 0}, 1), "orbitals beyond the range");
    refuses(range, pair(4, {2, 2}, largest), "labels beyond the range");
    refuses(internal, kept({{-1, 1}}), "negative determinants");
    refuses(internal, kept({{1, -1}}), "negative roots");
    refuses(range, kept({{largest, 2}}), "elements beyond the range");
    refuses(range, kept({{largest / 4, 1}}), "bytes beyond the range");
    // Each label fits and only their sum does not.
    const Index half = Index{1} << 59;
    require(
        retained_columns<Binary64>(std::vector<LabelColumns>{{half, 1}, {half - 1, 1}}).back() ==
            largest - 7,
        "the largest sum of two labels");
    refuses(range, kept({{half, 1}, {half, 1}}), "a sum of labels beyond the range");
    // Two full blocks of 16 n^2 bytes fit below 2^63 and only the construction
    // step on top of them does not. Four orbitals fewer leave room for it.
    const Index n = 759250124;
    const TransitionCharge close = transition_charge<Binary64>(n - 4, {1, 0}, 1);
    require(16 * n * n > 0 && close.construction < largest - close.matrices &&
                close.construction > largest - 16 * n * n,
            "the step is smaller than what is left, but not with four orbitals more");
    refuses(range, pair(n, {1, 0}, 1), "matrices plus step beyond the range");
    refuses(internal, eigen({0, 0}, 0, false), "order 0");
    refuses(internal, eigen({0, 0}, 5, false), "order 5");
    refuses(internal, eigen({0, 0}, 1, true), "T1 without the order 2");
    // The largest block of T2' has 767680800 rows for 800 orbitals of one label:
    // its matrix and the copy of its T2 part fit separately, not together. With
    // 1000 orbitals the matrix alone does not fit.
    const auto t2 = rdm::detail::counted_condition_blocks(rdm::Condition::t2_prime,
                                                          std::vector<LabelCode>(800, 0));
    const Index d = std::ranges::max(t2, {}, &rdm::ConditionBlock::dimension).dimension;
    require(d == 767680800 && d * d <= largest / 8 && d * d > largest / 16,
            "one matrix of T2' fits and two do not");
    refuses(range, eigen(std::vector<LabelCode>(800, 0), 2, true), "T2' plus its copy");
    refuses(range, eigen(std::vector<LabelCode>(1000, 0), 2, true), "T2' alone");
    static_cast<void>(rdm::eigenvalue_charge<Binary64>(std::vector<LabelCode>(800, 0), 2, false));
    // With 1280 orbitals the matrix of T1 still fits, and the square of the largest
    // dimension of T2' is itself beyond the range, which linalg would refuse as an
    // internal error.
    const std::vector<LabelCode> many(1280, 0);
    const auto dimension = [&](rdm::Condition condition) {
        return std::ranges::max(rdm::detail::counted_condition_blocks(condition, many), {},
                                &rdm::ConditionBlock::dimension)
            .dimension;
    };
    const Index t1 = dimension(rdm::Condition::t1);
    const Index t2_prime = dimension(rdm::Condition::t2_prime);
    require(t1 == 1047756800 && t1 <= largest / 8 / t1 && t2_prime == 3144910080 &&
                t2_prime > largest / t2_prime,
            "T1 fits and the square of T2' does not");
    refuses(range, eigen(many, 2, true), "the square of the dimension of T2'");
    ActiveOrbitals broken;
    broken.classes = {OrbitalClass::active};
    broken.labels = {0, 0};
    broken.label_order = {0};
    refuses(
        internal, [&] { static_cast<void>(state_charge<Binary64>(broken, {1, 1}, 2, false)); },
        "labels and classes of different lengths");
}

template <RealScalar R> void run(const std::string& type) {
    columns<R>(type);
    natural_step<R>(type);
    pair_step<R>(type);
    for (const Shape& shape : shapes) {
        transitions<R>(shape, type);
        // Multiple precision needs only the labels; the sizes are the same.
        if (!Meter<R>::multiple || shape.orbitals <= 5) {
            states<R>(shape, type);
        }
    }
    for (const Shape& shape : large) {
        if (!Meter<R>::multiple) {
            transitions<R>(shape, type);
        }
    }
}

} // namespace

int main() {
    try {
        establish_numerical_context();
        counted_blocks();
        invalid_arguments();
        earlier_peak();
        partial_trace_decides();
        run<Binary32>("binary32");
        run<Binary64>("binary64");
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>("binary128");
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        mp_set_memory_functions(take, resize, release);
        run<MultiPrecision>("mpfr");
#endif
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

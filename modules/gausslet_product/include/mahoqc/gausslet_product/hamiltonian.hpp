#pragma once
#include "mahoqc/gausslet_product/dense.hpp"
#include "mahoqc/gausslet_product/errors.hpp"
#include "mahoqc/system/elements.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// Content of the export as one value, docs/design/gausslet-product.md, "Content of the export".
// No file format, key, checksum or version. All operators and error fields can be made again
// from it by rebuild_factors(), without the line and without an evaluation of the map.
// Lengths in bohr, energies in hartree.

namespace mahoqc::gausslet_product {

template <RealScalar Real> struct SystemData {
    std::vector<Index> charges;                 // Z_A
    std::vector<std::array<Real, 3>> positions; // R_A
    Index charge{};
    system::ElectronCounts electrons{};
    Real repulsion{}; // E_nuc, not contained in h
};

// Names the functions. No operator is made from it.
template <RealScalar Work> struct LineData {
    // The filter of each stage as the caller names it, for example "W652". The line does not
    // know its filters, so this name is not checked against it.
    std::vector<std::string> bank;
    gausslet::Line<Work> line{}; // width, stages and all transferred numbers
};

template <RealScalar Real> struct AxisData {
    gausslet::MapSpec<Real> map{};
    SiteLabels sites{};
    std::vector<Real> projections;          // distinct ones, in the order of the nuclei
    std::vector<std::vector<Index>> nuclei; // of each projection
    Index set{};                            // of the arrays
};

template <RealScalar Real> struct SumData {
    std::optional<gausslet::SumRequest<Real>> request; // absent for a sum given by a test
    gausslet::GaussianSum<Real> terms{};               // the merged term first
};

struct OneBodyData {
    Index charged_axis{};
    std::vector<std::vector<Index>> groups; // of nuclei with equal projections on the others
};

enum class InteractionStatus { present, not_prepared, refused };

template <RealScalar Real, RealScalar Work> struct InteractionData {
    std::string rule;
    std::vector<gausslet::PairFactors<Real, Work>> pairs; // of each set, not divided by weights
};

struct Conventions {
    std::string order, two_electron, energy, length;
    std::string array_type, record_type; // Real and Work
    Index array_precision{}, record_precision{};

    bool operator==(const Conventions&) const = default;
};

// The numbers of the sum that bound its error, none of them an energy.
template <RealScalar Work> struct SumErrors {
    Work alias{}, merged{}; // epsilon_a, epsilon_l at the range
    Work contact{};         // pi / tau_+^2
    Work lowest{};          // omega_*, the weight of the merged term
    Work rounding{};        // estimate for the stored weights and exponents
};

// For GPB-EQ-107 with charges of the reader.
template <RealScalar Work> struct InteractionNorms {
    std::array<Work, 3> weights{};             // rho of each axis
    std::vector<std::array<Work, 3>> p, error; // p_q and epsilon_q, the axes of each term
};

template <RealScalar Work> struct ErrorData {
    OneBodyErrors<Work> one_body{};
    std::optional<SumErrors<Work>> sum;                // with a request of the sum
    std::optional<InteractionNorms<Work>> interaction; // with P
};

// Complete column-major matrices, only if requested.
template <RealScalar Real> struct DenseData {
    std::optional<std::vector<Real>> one_body, interaction;
};

// Owns all it has; a copy shares nothing. A move is a copy, so none is left empty. An
// assignment that fails leaves the old value. The members can be changed, therefore
// rebuild_factors() checks all of them.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
struct HamiltonianData {
    SystemData<Real> system;
    LineData<Work> line;
    std::array<AxisData<Real>, 3> axes;
    std::vector<AxisFactors<Real, Work>> sets; // sites, weights, S, T, I of the distinct axes
    std::string metric;
    SumData<Real> sum;
    OneBodyData one_body;
    InteractionStatus status = InteractionStatus::not_prepared;
    std::string reason; // why there is no interaction, else empty
    std::optional<InteractionData<Real, Work>> interaction;
    Conventions conventions;
    ErrorData<Work> errors;
    DenseData<Real> dense;

    HamiltonianData() = default;
    HamiltonianData(const HamiltonianData&) = default;
    ~HamiltonianData() = default;
    HamiltonianData& operator=(const HamiltonianData& other) {
        HamiltonianData copy(other);
        exchange(system, copy.system);
        exchange(line, copy.line);
        exchange(axes, copy.axes);
        exchange(sets, copy.sets);
        exchange(metric, copy.metric);
        exchange(sum, copy.sum);
        exchange(one_body, copy.one_body);
        exchange(status, copy.status);
        exchange(reason, copy.reason);
        exchange(interaction, copy.interaction);
        exchange(conventions, copy.conventions);
        exchange(errors, copy.errors);
        exchange(dense, copy.dense);
        return *this;
    }

  private:
    template <class Part> static void exchange(Part& mine, Part& other) noexcept {
        static_assert(std::is_nothrow_move_assignable_v<Part>);
        mine = std::move(other);
    }
};

template <RealScalar Real> struct ExportRequest {
    std::vector<std::string> bank;    // for each stage of the line
    std::string refusal;              // text of the refusal by add_interaction, if there was one
    std::optional<Index> dense_limit; // bytes of one matrix; no dense matrix without it
};

namespace detail {

inline constexpr const char* metric_text =
    "The metric of the functions is the identity. The measured overlaps show the defect.";
inline constexpr const char* unprepared_text = "The interaction was not prepared.";
inline constexpr const char* rule_text =
    "(ii|kk) = V_ik = sum_q omega_q P^x P^y P^z / (w_i w_k), with P not divided by the weights. "
    "All other two-electron integrals are zero. The rule is meant for the operator "
    "1/2 sum_ik V_ik a+_is a+_kt a_kt a_is, summed over the spins s and t. "
    "Written with the site charges n it is 1/2 n.V n with the additional one-body term "
    "-1/2 sum_i V_ii n_i, without which it is wrong.";

template <RealScalar Real, RealScalar Work> Conventions conventions() {
    return {"Function i = i_x + n_x (i_y + n_y i_z), all numbers from zero, x fastest. "
            "Matrices are column-major and complete. h = T + V without the nuclear repulsion.",
            "Chemists' order (ij|kl), with i and j on the first electron.",
            "hartree",
            "bohr",
            std::string(scalar_traits<Real>::name),
            std::string(scalar_traits<Work>::name),
            Index(scalar_traits<Real>::precision()),
            Index(scalar_traits<Work>::precision())};
}

template <RealScalar Real, RealScalar Work>
SumErrors<Work> sum_errors(const gausslet::GaussianSum<Real>& sum) {
    const Work node = math::convert<Work>(sum.node);
    return {math::convert<Work>(sum.alias), math::convert<Work>(sum.merged),
            Work(math::pi<Work>() / node / node), math::convert<Work>(sum.weights.front()),
            math::convert<Work>(sum.rounding)};
}

template <RealScalar Real, RealScalar Work>
InteractionNorms<Work> interaction_norms(const ProductFactors<Real, Work>& factors) {
    InteractionNorms<Work> result{weight_errors(factors), {}, {}};
    const std::array<Work, 3> defect = overlap_defects(factors);
    for (Index q = 0; q < factors.plan().terms(); ++q) {
        const PairNorms<Work> x = pair_norms(factors, defect, q);
        result.p.push_back(x.norm);
        result.error.push_back(x.error);
    }
    return result;
}

template <RealScalar Real>
system::Molecule<Real> molecule(const std::vector<Index>& charges,
                                const std::vector<std::array<Real, 3>>& positions, Index charge,
                                Index multiplicity) {
    io::SystemInput<Real> input;
    for (std::size_t a = 0; a < charges.size(); ++a) {
        io::Atom<Real> atom;
        atom.element = std::string(system::element_symbol(static_cast<int>(charges[a])));
        atom.position = positions[a];
        input.geometry.atoms.push_back(std::move(atom));
    }
    input.charge = charge;
    input.multiplicity = multiplicity;
    return system::make_molecule(input);
}

} // namespace detail

template <RealScalar Real, RealScalar Work>
ProductFactors<Real, Work> rebuild_factors(const HamiltonianData<Real, Work>& data);

// Copies everything. The factors do not know the charge of the molecule, so the molecule is
// given again and must have the same nuclei. At the end the factors are made again from the
// data and dropped, so that no data leave this function that the reader would refuse. Every
// limit of the reader is one that the integrals of G1 keep, but for one of resources (grid());
// arrays that a caller has made may not. The peak storage is in the design. A refusal or a
// failed allocation returns nothing.
template <RealScalar Real, RealScalar Work>
HamiltonianData<Real, Work> export_hamiltonian(const system::Molecule<Real>& molecule,
                                               const ProductFactors<Real, Work>& factors,
                                               const ExportRequest<Real>& request) {
    using detail::require;
    const auto kind = ErrorKind::invalid_input;
    const auto& plan = factors.plan();
    HamiltonianData<Real, Work> data;

    data.system.charges = plan.charges();
    data.system.positions = plan.positions();
    bool same = molecule.nuclei().size() == plan.charges().size();
    for (std::size_t a = 0; same && a < plan.charges().size(); ++a)
        same = molecule.nuclei()[a].atomic_number == plan.charges()[a] &&
               molecule.nuclei()[a].position == plan.positions()[a];
    require(same, kind, "Factors belong to another molecule");
    data.system.charge = molecule.charge();
    data.system.electrons = molecule.electron_counts();
    data.system.repulsion = system::nuclear_repulsion_energy(molecule);

    data.line.line = factors.line();
    data.line.bank = request.bank;
    require(gausslet::detail::size(request.bank.size()) == data.line.line.expansion.stages, kind,
            "One name of a filter for each stage of the line");
    for (const std::string& name : request.bank)
        require(!name.empty(), kind, "Filter without a name");

    for (std::size_t i = 0; i < 3; ++i) {
        const auto& axis = plan.axes()[i];
        auto& result = data.axes[i];
        result.map = axis.map;
        result.sites = axis.sites;
        result.projections = axis.projections;
        result.nuclei.resize(axis.projections.size());
        for (std::size_t a = 0; a < axis.projection.size(); ++a)
            result.nuclei[static_cast<std::size_t>(axis.projection[a])].push_back(
                static_cast<Index>(a));
        result.set = plan.sets()[i];
        if (result.set == gausslet::detail::size(data.sets.size()))
            data.sets.push_back(factors.axis(i));
    }
    data.metric = detail::metric_text;
    data.sum = {plan.sum_request(), plan.sum()};
    data.one_body = {gausslet::detail::size(plan.charged_axis()), plan.groups()};

    data.errors.one_body = one_body_errors(factors);
    if (plan.sum_request().has_value())
        data.errors.sum = detail::sum_errors<Real, Work>(plan.sum());
    if (factors.has_interaction()) {
        require(request.refusal.empty(), kind, "Refusal of an interaction that is there");
        data.status = InteractionStatus::present;
        auto& pairs = data.interaction.emplace().pairs;
        data.interaction->rule = detail::rule_text;
        for (std::size_t i = 0; i < 3; ++i)
            if (plan.sets()[i] == gausslet::detail::size(pairs.size()))
                pairs.push_back(factors.pairs(i));
        data.errors.interaction = detail::interaction_norms(factors);
    } else {
        data.status =
            request.refusal.empty() ? InteractionStatus::not_prepared : InteractionStatus::refused;
        data.reason = request.refusal.empty() ? detail::unprepared_text : request.refusal;
    }
    data.conventions = detail::conventions<Real, Work>();
    if (request.dense_limit.has_value()) {
        const auto copy = [](const linalg::Matrix<Real>& matrix) -> std::vector<Real> {
            const Real* first = matrix.view().data();
            return std::vector<Real>(first, first + matrix.rows() * matrix.columns());
        };
        data.dense.one_body = copy(one_body_matrix(factors, *request.dense_limit));
        if (factors.has_interaction())
            data.dense.interaction = copy(interaction_matrix(factors, *request.dense_limit));
    }
    static_cast<void>(rebuild_factors(data));
    return data;
}

namespace detail {

// Whether both are finite and agree in every bit, the sign of a zero included.
template <RealScalar Type> bool same(const Type& a, const Type& b) {
    return math::is_finite(a) && a == b && (a != 0 || (1 / a > 0) == (1 / b > 0));
}

// Checks of the data, docs/design/gausslet-product.md#checks. A relation of exact, correctly
// rounded operations is tested in every bit. One with an exponential or a logarithm, which
// another library may round in another way, and those of the sites have a tolerance.
struct Rebuilder {
    static void hold(bool good, const char* reason) {
        require(good, ErrorKind::invalid_input, reason);
    }
    template <class Type> static Index size(const std::vector<Type>& x) {
        return gausslet::detail::size(x.size());
    }
    template <RealScalar Type> static bool nonnegative(const Type& x) {
        return math::is_finite(x) && x >= 0;
    }
    // x to a few roundings of Real.
    template <RealScalar Real, RealScalar Work> static bool near(const Real& x, const Work& own) {
        const Work part = 128 * math::convert<Work>(gausslet::detail::unit<Real>());
        return math::is_finite(own) && math::abs(Work(math::convert<Work>(x) - own)) <= part * own;
    }

    // Lengths -------------------------------------------------------------------------

    template <RealScalar Real, RealScalar Work>
    static bool shaped(const gausslet::OneBody<Real, Work>& x, Index n, Index terms,
                       Index centers) {
        return x.size == n && x.exponents == terms &&
               size(x.records) == product({terms, centers}) &&
               size(x.values) == product({n, n, terms, centers});
    }

    // Number of the regular nodes. G1 limits the number of terms and not the labels: with a
    // range of 2^4000000 bohr they are near -10^6 in MPFR. Between these limits twice a label
    // and its neighbors are numbers of Index. No sum comes near them, since exp(2 q h) is a
    // number of the type, and h is at least about 7/p with p bits.
    static Index node_count(Index first, Index last) {
        const Index limit = std::numeric_limits<Index>::max() / 4;
        hold(first > -limit && last < limit && first < last &&
                 last - first <= gausslet::detail::term_limit - 2,
             "Range of the nodes is not that of the terms");
        return last - first + 1;
    }

    // Every length against the others, before anything is copied or indexed.
    template <RealScalar Real, RealScalar Work>
    static void lengths(const HamiltonianData<Real, Work>& data) {
        const Index nuclei = size(data.system.charges);
        hold(nuclei > 0 && size(data.system.positions) == nuclei, "One position for each charge");
        const auto& line = data.line.line;
        hold(!data.line.bank.empty() && size(data.line.bank) == line.expansion.stages,
             "One name of a filter for each stage of the line");
        hold(line.expansion.storage.size() == line.expansion.taps.values.size() &&
                 !line.weighted.empty() && !line.fine.values.empty() &&
                 size(line.fine.values) <= 4097 &&
                 line.fine.values.size() == line.fine.radii.size() &&
                 line.metric.values.size() == line.metric.radii.size(),
             "Numbers of the line do not belong together");
        // The lags that gram_row() forms. No amplitude and no overlap is needed for them.
        const Index taps = size(line.expansion.taps.values);
        hold(gausslet::detail::centered(line.expansion.taps.first, taps),
             "Range of the amplitudes is not that of their number");
        const Index reach = gausslet::detail::add(taps - 1, size(line.fine.values) - 1);
        hold(size(line.metric.values) ==
                 reach / gausslet::detail::power_of_three(line.expansion.stages) + 1,
             "Row of the metric of another length");
        const auto& domain = line.domain;
        hold(domain.sites >= 0 && domain.sites <= 4096 && domain.extent >= 0 &&
                 domain.extent <= 4096,
             "Invalid domain of the line");
        const Index terms = size(data.sum.terms.exponents);
        hold(terms > 0 && size(data.sum.terms.weights) == terms,
             "Sum without a weight for each exponent");
        if (data.sum.request.has_value())
            hold(node_count(data.sum.terms.first, data.sum.terms.last) == terms - 1,
                 "Range of the nodes is not that of the terms");

        const bool present = data.interaction.has_value();
        Index sets = 0, functions = 1;
        for (const AxisData<Real>& x : data.axes) {
            hold(x.sites.first <= x.sites.last && x.sites.first >= -domain.sites &&
                     x.sites.last <= domain.sites,
                 "Invalid range of sites");
            functions *= x.sites.last - x.sites.first + 1; // below 2^39
            Index found = 0;
            for (const auto& group : x.nuclei)
                found += size(group);
            hold(x.projections.size() == x.nuclei.size() && found == nuclei,
                 "Projections and nuclei of an axis do not belong together");
            hold(!x.map.centers.empty() && x.map.centers.size() == x.map.cores.size() &&
                     x.map.centers.size() <= x.projections.size(),
                 "Centers and cores of a map do not belong together");
            hold(x.set >= 0 && x.set <= sets, "Arrays of the axes in another order");
            sets = std::max(sets, x.set + 1);
        }
        hold(size(data.sets) == sets && (!present || size(data.interaction->pairs) == sets),
             "Another number of sets of arrays");
        for (const AxisData<Real>& x : data.axes) {
            const Index n = x.sites.last - x.sites.first + 1;
            const auto& set = data.sets[static_cast<std::size_t>(x.set)];
            hold(size(set.sites) == n && size(set.weights) == n && shaped(set.overlap, n, 1, 1) &&
                     shaped(set.kinetic, n, 1, 1) &&
                     shaped(set.gaussian, n, terms, size(x.projections)),
                 "Array of another size");
            if (!present)
                continue;
            const auto& pair = data.interaction->pairs[static_cast<std::size_t>(x.set)];
            hold(pair.size == n && pair.exponents == terms && size(pair.records) == terms &&
                     size(pair.values) == product({n, n, terms}),
                 "Pair factors of another size");
        }
        Index grouped = 0;
        for (const auto& group : data.one_body.groups)
            grouped += size(group);
        hold(grouped == nuclei, "Groups and nuclei do not belong together");
        if (const auto& x = data.errors.interaction; x.has_value())
            hold(size(x->p) == terms && size(x->error) == terms,
                 "Norms of another number of terms");
        for (const auto* x : {&data.dense.one_body, &data.dense.interaction})
            hold(!x->has_value() || size(**x) == product({functions, functions}),
                 "Dense matrix of another size");
    }

    template <RealScalar Real, RealScalar Work>
    static void interaction(const HamiltonianData<Real, Work>& data) {
        const bool present = data.interaction.has_value();
        hold(data.status == InteractionStatus::present ||
                 data.status == InteractionStatus::not_prepared ||
                 data.status == InteractionStatus::refused,
             "Unknown status of the interaction");
        hold(present == (data.status == InteractionStatus::present) &&
                 present == data.errors.interaction.has_value() && present == data.reason.empty() &&
                 (present || !data.dense.interaction.has_value()) &&
                 (data.status == InteractionStatus::not_prepared) ==
                     (data.reason == unprepared_text),
             "Status of the interaction does not fit to the data");
        hold(!present || data.interaction->rule == rule_text, "Another rule for the interaction");
    }

    // System, line, maps, sum ------------------------------------------------------------

    template <RealScalar Real> static void system(const SystemData<Real>& x) {
        for (const Index z : x.charges)
            hold(z >= 1 && z <= 118, "Charge of no element");
        for (const auto& position : x.positions)
            for (const Real& value : position)
                hold(math::is_finite(value), "Position is not finite");
        const auto& n = x.electrons;
        hold(n.beta >= 0 && n.alpha >= n.beta && n.alpha < std::numeric_limits<Index>::max(),
             "Invalid numbers of electrons");
        const system::Molecule<Real> own =
            molecule(x.charges, x.positions, x.charge, n.alpha - n.beta + 1);
        const auto& counts = own.electron_counts();
        hold(counts.total == n.total && counts.alpha == n.alpha,
             "Numbers of electrons do not belong to the charge");
        hold(same(system::nuclear_repulsion_energy(own), x.repulsion),
             "Nuclear repulsion does not belong to the nuclei");
    }

    // What assemble(), receive_fine() and MappedBasis require. The row of the metric is made
    // again. No function of the line is evaluated.
    template <RealScalar Work> static void line(const LineData<Work>& x) {
        for (const std::string& name : x.bank)
            hold(!name.empty(), "Filter without a name");
        const auto& line = x.line;
        const auto& width = line.expansion.width;
        hold(line.spacing.value == 1 && line.spacing.error == 0, "Line without unit spacing");
        gausslet::detail::check_width(width);
        hold(line.fine.width.numerator == width.numerator &&
                 line.fine.width.denominator == width.denominator,
             "Two widths of one line");
        bool good = same(line.weighted[0], line.expansion.preparation);
        for (std::size_t m = 0; m < line.weighted.size(); ++m)
            good = good && nonnegative(line.weighted[m]) &&
                   line.weighted[m] >= line.weighted[m > 0 ? m - 1 : 0];
        for (const Work* value :
             {&line.budgets.point[0], &line.budgets.point[1], &line.budgets.point[2],
              &line.budgets.area, &line.budgets.moment, &line.budgets.metric})
            good = good && positive(*value);
        hold(good, "Invalid number of the line");

        // S_n = exp(-(n / 2 rho)^2) of GLT-EQ-101. The exponent magnifies its roundings.
        const Work unit = gausslet::detail::unit<Work>();
        const auto fine = [&](Index n) -> std::pair<Work, Work> {
            const Index a = n * width.denominator, b = 2 * Index(width.numerator);
            const Work square = math::from_integer<Work>(a * a) / math::from_integer<Work>(b * b);
            return {square, math::exp(Work(-square))};
        };
        for (std::size_t n = 0; n < line.fine.values.size(); ++n) {
            const Work &value = line.fine.values[n], &radius = line.fine.radii[n];
            const auto [square, own] = fine(static_cast<Index>(n));
            good = good && nonnegative(radius) && radius <= 2 * unit * value &&
                   math::abs(Work(value - own)) <= Work(16 + 4 * square) * unit * own &&
                   (n > 0 || (value == 1 && radius == 0));
        }
        const auto [square, omitted] = fine(size(line.fine.values));
        const Work least = omitted * Work(1 - Work(16 + 4 * square) * unit);
        hold(good && least <= 4 * unit * unit && math::is_finite(line.fine.tail) &&
                 line.fine.tail >= 2 * least,
             "Fine overlaps do not belong to the width");

        const gausslet::GramRow<Work> own =
            gausslet::gram_row(line.expansion, line.fine, line.budgets.metric);
        good = own.values.size() == line.metric.values.size() &&
               same(own.arithmetic, line.metric.arithmetic) &&
               same(own.omitted, line.metric.omitted) && same(own.transfer, line.metric.transfer) &&
               same(own.defect, line.metric.defect);
        for (std::size_t j = 0; good && j < own.values.size(); ++j)
            good = same(own.values[j], line.metric.values[j]) &&
                   same(own.radii[j], line.metric.radii[j]);
        hold(good, "Metric does not belong to the line");
    }

    template <RealScalar Real, RealScalar Work>
    static void axes(const HamiltonianData<Real, Work>& data) {
        const auto& positions = data.system.positions;
        for (std::size_t i = 0; i < 3; ++i) {
            const AxisData<Real>& x = data.axes[i];
            // Every nucleus belongs to one projection, because the projections differ, the
            // numbers of each increase, and there are as many as nuclei.
            for (std::size_t k = 0; k < x.projections.size(); ++k) {
                hold(!x.nuclei[k].empty() && (k == 0 || x.nuclei[k - 1][0] < x.nuclei[k][0]),
                     "Projections of an axis in another order");
                for (std::size_t m = 0; m < k; ++m)
                    hold(x.projections[m] != x.projections[k], "Projections of an axis are equal");
                Index before = -1;
                for (const Index a : x.nuclei[k]) {
                    hold(a > before && a < size(positions),
                         "Nuclei of a projection in another order");
                    const Real& own = positions[static_cast<std::size_t>(a)][i];
                    hold(before < 0 ? same(x.projections[k], own) : x.projections[k] == own,
                         "Projection of a nucleus is not its position");
                    before = a;
                }
            }
            gausslet::detail::check(x.map);
            hold(same(x.map.spacing, data.axes[0].map.spacing), "Axes of different outer spacing");
        }
        centers(data);
        strengths<Real, Work>(data);
    }

    // GPB-EQ-003 again. The product of core factor and strength is taken from the first core,
    // so a core and the limit of a quarter are known to a few roundings only.
    template <RealScalar Real, RealScalar Work>
    static void centers(const HamiltonianData<Real, Work>& data) {
        const auto& charges = data.system.charges;
        std::vector<std::size_t> order(charges.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) { return charges[a] > charges[b]; });
        const Work smallest = math::convert<Work>(data.axes[0].map.cores[0]);
        const Work doubt = 8 * math::convert<Work>(scalar_traits<Real>::epsilon());
        const char* reason = "Centers of a map do not belong to the nuclei";
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& map = data.axes[i].map;
            std::size_t made = 0;
            for (const std::size_t b : order) {
                const Real& x = data.system.positions[b][i];
                const Work core = smallest * Work(math::from_integer<Work>(charges[order[0]]) /
                                                  math::from_integer<Work>(charges[b]));
                bool inside = false, limit = false;
                for (std::size_t k = 0; k < made; ++k) {
                    const Work apart =
                        4 * math::convert<Work>(Real(math::abs(Real(map.centers[k] - x))));
                    inside = inside || apart <= core * Work(1 - doubt);
                    limit = limit || apart <= core * Work(1 + doubt);
                }
                const bool next = made < map.centers.size() && same(map.centers[made], x) &&
                                  map.cores[made] >= scalar_traits<Real>::smallest_normal() &&
                                  near(map.cores[made], core);
                if (inside || (limit && !next))
                    continue;
                hold(next, reason);
                ++made;
            }
            hold(made == map.centers.size(), reason);
        }
    }

    // One strength was requested. Only two centers that were both put on sites lower it, and
    // by less than a quarter. How the centers were to be placed is not exported.
    template <RealScalar Real, RealScalar Work>
    static void strengths(const HamiltonianData<Real, Work>& data) {
        const Work doubt = Work(1) / 1024;
        for (const auto& a : data.axes)
            for (const auto& b : data.axes) {
                const Work x = gausslet::detail::evaluated_strength<Work>(*a.map.strength);
                const Work y = gausslet::detail::evaluated_strength<Work>(*b.map.strength);
                const bool lowered = b.map.centers.size() == 2;
                hold(x * Work(3 - 4 * doubt) / 4 <= y &&
                         (a.map.centers.size() == 2 ||
                          (lowered ? y <= x * Work(1 + doubt)
                                   : same(*a.map.strength, *b.map.strength))),
                     "Axes of different strength");
            }
    }

    // The formulas of CGS-EQ-001 and CGS-EQ-002 for the stored step and nodes, and the choice of
    // both by the request. Without a request nothing but the form of the terms is known.
    template <RealScalar Real, RealScalar Work> static void sum(const SumData<Real>& x) {
        const auto& s = x.terms;
        for (std::size_t q = 0; q < s.exponents.size(); ++q) {
            hold(positive(s.exponents[q]) && positive(s.weights[q]),
                 "Term of the sum is not positive and finite");
            hold(q == 0 || s.exponents[q - 1] < s.exponents[q], "Exponents do not increase");
        }
        for (const Real* value :
             {&s.step, &s.node, &s.alias, &s.merged, &s.rounding, &s.evaluation})
            hold(nonnegative(*value), "Invalid number of the sum");
        if (!x.request.has_value())
            return;
        const gausslet::SumRequest<Real>& r = *x.request;
        hold(positive(r.range) && positive(r.last_node) &&
                 r.tolerance >= 4 * gausslet::detail::unit<Real>(),
             "Invalid request of the sum");
        const Work tolerance = math::convert<Work>(r.tolerance), h = math::convert<Work>(s.step);
        const Work range = math::convert<Work>(r.range), least = math::convert<Work>(r.last_node);
        const Work pi = math::pi<Work>(), scale = math::sqrt(pi), root = math::sqrt(Work(8));
        const Work narrow = math::convert<Work>(gausslet::detail::unit<Real>());
        const Work more = 1 + 128 * narrow;
        const char* reason = "Numbers of the sum do not meet its request";
        hold(near(s.step, Work(pi * pi / (2 * math::log1p(Work(root / tolerance))))), reason);
        const auto node = [&](Index q) -> Work { return gausslet::detail::power(q, h); };
        const auto merged = [&](Index q) -> Work {
            const Work b = range * node(q - 1), square = b * b;
            const Work share = h / Work(scale * Work(-math::expm1(Work(-5 * h))));
            return Work(Work(b * share) * square) * square;
        };
        const Work alias = root / math::expm1(Work(pi * pi / (2 * h)));
        hold(s.alias <= r.tolerance && near(s.alias, alias) && s.merged <= r.tolerance &&
                 near(s.merged, merged(s.first)) && merged(s.first + 1) * more >= tolerance &&
                 s.node >= r.last_node && near(s.node, node(s.last)) &&
                 node(s.last - 1) <= least * more,
             reason);
        const Work stored = 44 * gausslet::detail::unit<Work>() + 3 * narrow;
        const Work direct = stored + math::from_integer<Work>(size(s.exponents) + 9) * narrow;
        hold(near(s.rounding, Work(stored * Work(1 + alias))) &&
                 near(s.evaluation, Work(direct * Work(1 + alias))),
             "Rounding of the sum is not that of its terms");

        const Work ratio = math::exp(h), factor = 2 * h / scale;
        const char* term = "Term of the sum does not belong to its step";
        hold(near(s.exponents[0], Work(gausslet::detail::power(2 * s.first, h) /
                                       Work(Work(ratio + 1) * ratio + 1))) &&
                 near(s.weights[0], Work(factor * node(s.first) / math::expm1(h))),
             term);
        for (Index q = s.first; q <= s.last; ++q) {
            const std::size_t k = static_cast<std::size_t>(q - s.first + 1);
            hold(near(s.exponents[k], gausslet::detail::power(2 * q, h)) &&
                     near(s.weights[k], Work(factor * node(q))),
                 term);
        }
    }

    // Sites -------------------------------------------------------------------------------

    // Bound of the density of a map, as in MappedBasis.
    template <RealScalar Work, RealScalar Real>
    static Work density_bound(const gausslet::MapSpec<Real>& map) {
        Work result = 1 / math::convert<Work>(map.spacing);
        for (const Real& core : map.cores)
            result += 1 / Work(math::convert<Work>(*map.strength) * math::convert<Work>(core));
        hold(positive(result), "Density of a map outside the range");
        return result;
    }

    // The density lies between 1/l and its bound, and the first center on site zero. This gives
    // both limits of the distance of each site from its neighbor and from that center. Rounded
    // positions may be equal; their radii contain the rounding.
    template <RealScalar Real, RealScalar Work>
    static void sites(const AxisData<Real>& axis, const std::vector<gausslet::Stored<Real>>& all) {
        const auto wide = [](const Real& x) -> Work { return math::convert<Work>(x); };
        const auto& map = axis.map;
        const Work spacing = wide(map.spacing), strength = wide(*map.strength);
        const Work zero = wide(map.centers[0]);
        const Work eps = scalar_traits<Work>::epsilon(),
                   narrow = wide(scalar_traits<Real>::epsilon());
        const Work tiny = wide(scalar_traits<Real>::smallest_normal());

        // The offset of GCM-EQ-003, the only logarithms of a map that are taken here.
        Work arcs(0), length(math::abs(Work(zero / spacing)));
        for (std::size_t a = 1; a < map.centers.size(); ++a) {
            const Work arc =
                math::asinh(Work(Work(zero - wide(map.centers[a])) / wide(map.cores[a])));
            arcs += arc;
            length += math::abs(arc) / strength;
        }
        const Work offset = zero / spacing + arcs / strength;
        const Work moved = narrow * math::abs(offset) + tiny +
                           math::from_integer<Work>(4 * size(map.centers) + 32) * eps * length;
        hold(math::abs(Work(wide(map.offset) - offset)) <= moved,
             "First center of a map is not on site zero");

        const Work low = Work(1 - 64 * eps) / density_bound<Work>(map);
        const Work high = spacing * Work(1 + 64 * eps), shift = 2 * spacing * moved;
        // MappedBasis::require_local for the radius before the rounding to Real.
        const Work least = math::sqrt(eps) * spacing / strength;
        const auto between = [&](const Work& apart, Index count, const Work& doubt) -> bool {
            const Work n = math::from_integer<Work>(count);
            return apart >= n * low - doubt && apart <= n * high + doubt;
        };
        for (std::size_t j = 0; j < all.size(); ++j) {
            const Work x = wide(all[j].value), radius = wide(all[j].error);
            hold(radius <= least + narrow * math::abs(x) + tiny,
                 "Position of a site too uncertain");
            const Index label = axis.sites.first + static_cast<Index>(j);
            const Work rounding = 8 * eps * Work(math::abs(x) + math::abs(zero));
            hold(between(label < 0 ? Work(zero - x) : Work(x - zero), label < 0 ? -label : label,
                         Work(radius + shift + rounding)),
                 "Site too near or too far from the first center");
            if (j == 0)
                continue;
            const Work before = wide(all[j - 1].value);
            hold(between(Work(x - before), 1,
                         Work(radius + wide(all[j - 1].error) +
                              8 * eps * Work(math::abs(x) + math::abs(before)))),
                 "Sites too near or too far from each other");
        }
    }

    // Records -----------------------------------------------------------------------------

    // What all arrays of one request share. The accuracy is not exported; its goal is bounded
    // by the steps, which MappedBasis chooses by it: 8 up to 16 bits, 12 up to 48 bits, and at
    // least 10 beyond.
    template <RealScalar Work> struct Grid {
        Index steps;                 // of rule U, per site, before a halving
        Work goal;                   // at least the relative goal
        std::optional<Work> sharp{}; // step of rule V before a halving
    };
    // What the records of one axis are compared with.
    template <RealScalar Real, RealScalar Work> struct Axis {
        Index sites, halo;
        Work density, spacing; // bound of the density
    };

    template <RealScalar Work>
    static Grid<Work> grid(const gausslet::Quadrature<Work>& q, Index sites) {
        // A limit of resources and not one of G1: the tables of so many nodes would need some
        // 79 TB. Below it no count here leaves the range of Index. Only the first record of the
        // weights is asked, the others follow from its steps.
        hold(q.nodes <= Index(1) << 40, "Invalid step of the integrals");
        const Index steps =
            (std::max(q.nodes, Index(1)) - 1) / (sites - 1 + 2 * q.halo) / (q.halved ? 2 : 1);
        hold(steps >= 8 && steps % 2 == 0, "Invalid step of the integrals");
        return {steps, gausslet::detail::scale(Work(1), steps == 8 ? -1 : steps == 12 ? -17 : -49)};
    }

    template <RealScalar Work>
    static void uniform(const gausslet::Quadrature<Work>& q, Index sites, Index halo,
                        const Grid<Work>& g) {
        const Index steps = q.halved ? 2 * g.steps : g.steps;
        hold(q.halo == halo && q.nodes == steps * (sites - 1 + 2 * halo) + 1 &&
                 same(q.step, Work(Work(1) / math::from_integer<Work>(steps))),
             "Record of an integral with another grid");
    }
    // Necessary bounds of both steps; not every pair within them belongs to a line. Beyond 48
    // bits both follow from N = (bits + 4) ln 2 and y, the inverse square of the width in sites:
    // steps - 2 < r <= steps with r = sqrt(N (y + 625/32)) / pi, and first = pi / sqrt(N (1 +
    // y/8)). The product r first falls from sqrt(625/32) to sqrt(8) as y grows, and N >= 53 ln 2.
    // So these limits hold for every line; 0.35 with 12 steps lies within them.
    template <RealScalar Work> static bool feasible(Index steps, const Work& first) {
        if (steps == 8)
            return first == Work(1) / 2;
        const Work more = 1 + Work(1) / 1024, pi = math::pi<Work>();
        const Work low = first * math::from_integer<Work>(steps);
        const Work high = first * math::from_integer<Work>(steps - 2);
        return low * low * more >= 8 && high * high <= Work(625) / 32 * more &&
               first * first * 53 * math::log(Work(2)) <= pi * pi * more;
    }
    template <RealScalar Work> static void sharp(const Work& step, bool halved, Grid<Work>& g) {
        const Work first = halved ? Work(2 * step) : step;
        hold(positive(step) &&
                 (g.sharp.has_value() ? same(first, *g.sharp) : feasible(g.steps, first)),
             "Record of an integral with another grid");
        g.sharp = first;
    }

    // Windows of rule V: the first number of nodes that reaches v = 1 and leaves out little
    // enough, and up to 4096 nodes more by request. `farthest` bounds v at the last number that
    // was not enough. For a one-body factor the exponential, which bounds what is left out, is
    // zero there at the latest.
    template <RealScalar Work> static Work farthest() {
        return math::sqrt(Work(-2 * math::log(scalar_traits<Work>::smallest_normal())));
    }
    template <RealScalar Work>
    static bool possible(Index window, const Work& first, const Work& farthest) {
        return window > 0 && math::from_integer<Work>(window) * first >= 1 &&
               math::from_integer<Work>(window - 4097) * first <= farthest;
    }
    // The largest window of a pair factor, recorded or not: smallest_window() demands
    // v^2 <= 600, and choose_window() fewer than 2^20 terms, of which 4 `sites` `steps` are
    // nodes of rule U and 8 (window + 4) + 1 those of rule V. `sites` has the enlarged halo.
    template <RealScalar Work>
    static Index largest_window(Index steps, Index sites, const Work& first) {
        const Index left = (Index(1) << 20) - 2 - product({4, sites, steps});
        const Index few = left / 8 - gausslet::detail::enlargement;
        hold(few > 0, "Counts of a pair record do not belong together");
        const Work most = 4097 + 25 / first; // 25^2 > 600
        return most < math::from_integer<Work>(few) ? gausslet::detail::to_site(math::floor(most))
                                                    : few;
    }

    // The conditions of an accepted array, attempt() and acceptable() of G1. `natural` bounds
    // the size that replaces the largest element below 1/256 of it.
    template <RealScalar Real, RealScalar Work>
    static void accepted(const gausslet::Quadrature<Work>& q, const Real* values, Index count,
                         const Work& natural, const Work& goal) {
        Real largest(0);
        for (Index k = 0; k < count; ++k)
            largest = math::max(largest, Real(math::abs(values[k])));
        hold(same(math::convert<Real>(q.largest), largest),
             "Record of an integral with another largest element");
        hold(same(q.scale, q.largest) ||
                 (q.scale > q.largest && q.scale <= natural / 256 * Work(1 + Work(1) / 1024)),
             "Record of an integral with another scale");
        hold(q.scale * goal >= math::convert<Work>(scalar_traits<Real>::smallest_normal()) &&
                 q.alternation * q.alternation <= Work(1) / 1000 &&
                 math::max(q.omitted, q.enlargement) <= goal / 8 && q.total() < goal,
             "Record of an integral that misses every goal");
    }

    template <RealScalar Real> static void symmetric(const Real* values, Index n) {
        for (Index k = 0; k < n; ++k)
            for (Index i = 0; i < k; ++i)
                hold(same(values[i + n * k], values[k + n * i]), "Matrix is not symmetric");
    }

    template <RealScalar Real, RealScalar Work>
    static void matrix(const gausslet::OneBody<Real, Work>& x, Index k, const Work& natural,
                       const Grid<Work>& g) {
        const Real* values = x.values.data() + k * x.size * x.size;
        const auto& q = x.records[static_cast<std::size_t>(k)];
        symmetric(values, x.size);
        accepted(q, values, x.size * x.size, natural, g.goal);
        output<Real>(q);
    }
    // The other factor of overlap and kinetic energy is exact, so `position` is zero. More sites
    // are tried for the weights and pair factors only, so all others by rule U have a zero
    // `enlargement`.
    template <RealScalar Work> static void unused(const Work& part) {
        hold(part == 0, "Record of an integral with a part that it does not have");
    }
    // The rounding to Real is one summand of the estimate.
    template <RealScalar Real, RealScalar Work>
    static void output(const gausslet::Quadrature<Work>& q) {
        hold(q.rounding >=
                 math::convert<Work>(gausslet::detail::unit<Real>()) * Work(q.largest / q.scale),
             "Record of an integral without its rounding");
    }

    template <RealScalar Real, RealScalar Work>
    static void one_body(const AxisFactors<Real, Work>& set, const std::vector<Real>& exponents,
                         const Axis<Real, Work>& axis, Grid<Work>& g) {
        const Index n = axis.sites, terms = size(exponents);
        for (const auto* q :
             {&set.weight_record, &set.overlap.records[0], &set.kinetic.records[0]}) {
            uniform(*q, n, axis.halo, g);
            hold(q->window == 0, "Record of an integral with another grid");
        }
        accepted(set.weight_record, set.weights.data(), n, Work(math::sqrt(axis.spacing)), g.goal);
        output<Real>(set.weight_record);
        matrix(set.overlap, 0, Work(1), g);
        matrix(set.kinetic, 0, Work(axis.density * axis.density), g);
        for (const auto* q : {&set.overlap.records[0], &set.kinetic.records[0]}) {
            unused(q->position);
            unused(q->enlargement);
        }
        const Work far = g.goal + math::convert<Work>(scalar_traits<Real>::epsilon());
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i)
                hold(math::abs(Work(math::convert<Work>(set.overlap(i, j)) - (i == j ? 1 : 0))) <=
                         far,
                     "Overlap is not the identity");
        const Work most = farthest<Work>();
        for (Index k = 0; k < size(set.gaussian.records); ++k) {
            const auto& q = set.gaussian.records[static_cast<std::size_t>(k)];
            const Work zeta = math::convert<Work>(exponents[static_cast<std::size_t>(k % terms)]);
            matrix(set.gaussian, k, math::min(Work(1), Work(axis.density / math::sqrt(zeta))), g);
            if (q.window == 0) {
                uniform(q, n, axis.halo, g);
                unused(q.enlargement);
            } else {
                sharp(q.step, q.halved, g);
                hold(q.halo == 0 && possible(q.window, *g.sharp, most) &&
                         q.nodes == (q.halved ? 4 : 2) * q.window + 1,
                     "Record of an integral with another grid");
            }
            if (k % terms == 0)
                continue;
            // One step for all exponents of a center, and rule V from one of them on.
            const gausslet::Quadrature<Work>& last =
                set.gaussian.records[static_cast<std::size_t>(k - 1)];
            hold(q.halved == last.halved && (q.window > 0 || last.window == 0),
                 "Records of the exponents do not belong together");
        }
    }

    template <RealScalar Real, RealScalar Work>
    static void pairs(const gausslet::PairFactors<Real, Work>& x,
                      const std::vector<Real>& exponents, const Axis<Real, Work>& axis,
                      Grid<Work>& g) {
        const Index n = axis.sites, all = n + 2 * (axis.halo + gausslet::detail::enlargement);
        const char* counts = "Counts of a pair record do not belong together";
        for (Index k = 0; k < x.exponents; ++k) {
            const auto place = static_cast<std::size_t>(k);
            const auto& r = x.records[place];
            const auto& q = r.sum;
            const Real* values = x.values.data() + k * n * n;
            symmetric(values, n);
            const Work width = 1 / math::sqrt(math::convert<Work>(exponents[place]));
            accepted(q, values, n * n, Work(math::min(axis.spacing, width)), g.goal);
            uniform(q, n, axis.halo, g);
            sharp(r.sharp_step, q.halved, g);
            hold(same(q.alternation, math::max(r.inner_alternation, r.outer_alternation)) &&
                     same(q.refinement, math::max(math::max(r.inner_refinement, r.outer_refinement),
                                                  r.comparison)) &&
                     (r.compared > 0 || r.comparison == 0) && r.asymmetry <= g.goal &&
                     r.asymmetry <= 2 * r.before &&
                     r.before >= q.stepping() + math::max(q.omitted, q.enlargement),
                 "Parts of a pair record do not belong together");
            hold(r.uniform >= 0 && r.uniform <= q.nodes && r.local == q.nodes - r.uniform &&
                     r.compared >= 0 && r.compared <= q.nodes && r.row >= 0 && r.row <= r.column &&
                     r.column < n,
                 counts);
            // The allowance for underflow is in both, so neither is zero.
            hold(q.omitted > 0 && q.rounding > 0, "Parts of a pair record do not belong together");
            // Intervals of rule V at the nodes with the enlarged halo. The window is not in the
            // record if no node within the halo needs one, but the same limit holds for it.
            const Index level = q.halved ? 2 : 1, steps = level * g.steps;
            const Index largest = largest_window(g.steps, all, *g.sharp);
            const bool used = r.local + r.compared > 0;
            hold(used ? q.window <= largest && math::from_integer<Work>(q.window) * *g.sharp >= 1
                      : q.window == 0,
                 counts);
            const Index window = used ? q.window : largest;
            const Index local = steps * (all - 1) + 1 - r.uniform;
            hold(r.unresolved >= 0 && r.unresolved <= 2 * level * window * local, counts);
            // A sharper Gaussian needs rule V at the same nodes at least, and a halved rule
            // has all nodes of the first one.
            if (k > 0) {
                const gausslet::PairRecord<Work>& last = x.records[place - 1];
                hold(r.local >= last.local || (last.sum.halved && !q.halved), counts);
            }
        }
    }

    template <RealScalar Real, RealScalar Work>
    static void arrays(const ProductPlan<Real, Work>& plan,
                       const HamiltonianData<Real, Work>& data) {
        const std::vector<gausslet::PairFactors<Real, Work>> none;
        const auto& pair = data.interaction.has_value() ? data.interaction->pairs : none;
        check_arrays(plan, data.sets, pair);
        const auto& exponents = data.sum.terms.exponents;
        for (const auto& set : data.sets)
            hold(set.weight_record.halo >= 1 &&
                     set.weight_record.halo <= data.line.line.domain.extent -
                                                   gausslet::detail::enlargement -
                                                   (size(set.sites) - 1),
                 "Halo outside the certificate");
        Grid<Work> g = grid(data.sets[0].weight_record, size(data.sets[0].sites));
        for (std::size_t i = 0; i < 3; ++i) {
            const AxisData<Real>& from = data.axes[i];
            const auto place = static_cast<std::size_t>(from.set);
            if (std::find(plan.sets().begin(), plan.sets().begin() + i, from.set) !=
                plan.sets().begin() + i)
                continue; // the same map and sites
            const auto& set = data.sets[place];
            hold(math::convert<Work>(*from.map.strength) <= math::from_integer<Work>(g.steps),
                 "Density varies too fast for the first step");
            sites<Real, Work>(from, set.sites);
            const Axis<Real, Work> axis{size(set.sites), set.weight_record.halo,
                                        density_bound<Work>(from.map),
                                        math::convert<Work>(from.map.spacing)};
            one_body(set, exponents, axis, g);
            if (!data.interaction.has_value())
                continue;
            pairs(pair[place], exponents, axis, g);
            // The ratios to the regular weights need the map and the line. They were tested by
            // add_interaction(). What the division needs is tested here and, for the products,
            // with the factors.
            const Work error = element_error(set.weight_record); // positive
            for (const Real& weight : set.weights)
                hold(error * 1024 <= math::convert<Work>(weight),
                     "Weight is not safe to divide by");
        }
    }

    // The sites and nuclei must be closer than the range of the sum. The radii of the sites
    // are taken off, so no box is refused that the plan accepted.
    template <RealScalar Real, RealScalar Work>
    static void range(const ProductPlan<Real, Work>& plan,
                      const HamiltonianData<Real, Work>& data) {
        if (!data.sum.request.has_value())
            return;
        Work square(0);
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& sites = data.sets[static_cast<std::size_t>(plan.sets()[i])].sites;
            Work low =
                math::convert<Work>(sites.front().value) + math::convert<Work>(sites.front().error);
            Work high =
                math::convert<Work>(sites.back().value) - math::convert<Work>(sites.back().error);
            for (const Real& x : data.axes[i].projections) {
                low = math::min(low, math::convert<Work>(x));
                high = math::max(high, math::convert<Work>(x));
            }
            const Work length = math::max(Work(high - low), Work(0));
            square += length * length;
        }
        const Work reserve = Work(1) - 8 * scalar_traits<Work>::epsilon();
        hold(math::convert<Work>(data.sum.request->range) >= math::sqrt(square) * reserve,
             "Range of the Gaussian sum below the diagonal of the box");
    }

    // Results --------------------------------------------------------------------------------

    template <RealScalar Real> struct Equal {
        Index n;
        const std::vector<Real>& matrix;
        void operator()(Index i, Index k, const Real& value) const {
            hold(same(matrix[static_cast<std::size_t>(i + n * k)], value) &&
                     same(matrix[static_cast<std::size_t>(k + n * i)], value),
                 "Dense matrix does not belong to the arrays");
        }
    };

    // Fields and matrices against the arrays. They are formed again by the same operations,
    // each correctly rounded and none fused, so they must agree in every bit.
    template <RealScalar Real, RealScalar Work>
    static void derived(const ProductFactors<Real, Work>& factors,
                        const HamiltonianData<Real, Work>& data) {
        const char* field = "Error field does not belong to the arrays";
        const auto own = one_body_errors(factors);
        const auto& given = data.errors.one_body;
        hold(same(own.kinetic, given.kinetic) && same(own.metric, given.metric) &&
                 same(own.attraction, given.attraction),
             field);
        hold(data.sum.request.has_value() == data.errors.sum.has_value(), field);
        if (data.errors.sum.has_value()) {
            const SumErrors<Work> a = sum_errors<Real, Work>(data.sum.terms);
            const SumErrors<Work>& b = *data.errors.sum;
            hold(same(a.alias, b.alias) && same(a.merged, b.merged) && same(a.contact, b.contact) &&
                     same(a.lowest, b.lowest) && same(a.rounding, b.rounding),
                 field);
        }
        if (data.errors.interaction.has_value()) {
            const InteractionNorms<Work> a = interaction_norms(factors);
            const InteractionNorms<Work>& b = *data.errors.interaction;
            for (std::size_t i = 0; i < 3; ++i) {
                hold(same(a.weights[i], b.weights[i]), field);
                for (std::size_t q = 0; q < a.p.size(); ++q)
                    hold(same(a.p[q][i], b.p[q][i]) && same(a.error[q][i], b.error[q][i]), field);
            }
        }
        const Index n = factors.plan().sizes().functions;
        if (data.dense.one_body.has_value())
            one_body_elements(factors, true, Equal<Real>{n, *data.dense.one_body});
        if (data.dense.interaction.has_value())
            interaction_elements(factors, Equal<Real>{n, *data.dense.interaction});
    }

    // What the constructor and the actions multiply by the charges, which are at least one, so
    // that nothing can be lost below the normal range.
    template <RealScalar Real, RealScalar Work>
    static void finite(const ProductFactors<Real, Work>& factors) {
        const char* reason = "Factor times the charges is not finite";
        for (const auto& group : factors.grouped_)
            for (const Real& value : group)
                hold(math::is_finite(value), reason);
        for (Index a = 0; a < size(factors.plan().charges()); ++a)
            for (const Real& weight : factors.plan().sum().weights)
                hold(math::is_finite(Real(factors.charge(a) * weight)), reason);
    }

    template <RealScalar Real, RealScalar Work>
    static ProductFactors<Real, Work> factors(const HamiltonianData<Real, Work>& data) {
        hold(data.conventions == conventions<Real, Work>() && data.metric == metric_text,
             "Other conventions or types");
        interaction(data);
        lengths(data);
        system(data.system);
        line(data.line);
        axes(data);
        sum<Real, Work>(data.sum);

        PlanParts<Real, Work> parts{
            data.system.charges, data.system.positions, {}, data.sum.terms, {0}, data.sum.request};
        for (std::size_t i = 0; i < 3; ++i) {
            const AxisData<Real>& from = data.axes[i];
            AxisPlan<Real, Work>& to = parts.axes[i];
            to.map = from.map;
            to.sites = from.sites;
            to.projections = from.projections;
            to.projection.resize(data.system.charges.size());
            for (std::size_t k = 0; k < from.nuclei.size(); ++k)
                for (const Index a : from.nuclei[k])
                    to.projection[static_cast<std::size_t>(a)] = static_cast<Index>(k);
        }
        const ProductPlan<Real, Work> plan = Planner::complete(std::move(parts));
        for (std::size_t i = 0; i < 3; ++i)
            hold(plan.sets()[i] == data.axes[i].set, "Equal axes without common arrays");
        hold(gausslet::detail::size(plan.charged_axis()) == data.one_body.charged_axis &&
                 plan.groups() == data.one_body.groups,
             "Groups do not belong to the nuclei");
        arrays(plan, data);
        range(plan, data);

        typename ProductFactors<Real, Work>::Owned made{data.sets};
        if (data.interaction.has_value())
            made.pairs = data.interaction->pairs;
        ProductFactors<Real, Work> result(std::move(made), plan, std::nullopt);
        finite(result);
        derived(result, data);
        return result;
    }
};

} // namespace detail

// The factors of all operators, from the data alone. Neither the line nor a map is evaluated:
// they name the functions, and only their numbers are compared with each other. The result has
// no line, so an interaction cannot be added to it. It shares nothing with the data. Data that
// are invalid or contradict themselves are refused; all lengths are compared before anything is
// copied. A changed element that keeps the largest one and all fields is not noticed without a
// dense matrix.
template <RealScalar Real, RealScalar Work>
ProductFactors<Real, Work> rebuild_factors(const HamiltonianData<Real, Work>& data) {
    try {
        return detail::Rebuilder::factors(data);
    } catch (const Error& e) {
        throw Error(ErrorKind::invalid_input, "Hamiltonian data: " + std::string(e.what()));
    }
}

} // namespace mahoqc::gausslet_product

// Included in the application namespace. The matrices of `ci.density`, their checks,
// records and files: docs/design/rdm.md, "Output", "Checks and tolerances" and
// "Publication". The limits come from mahoqc::rdm::rounding_limit and
// ci::transition_trace_limit only. The vectors are used as they are; nothing is
// divided by their norms.
#pragma once

namespace rdm = mahoqc::rdm;

template <mahoqc::RealScalar R> R finite_value(const R& value, const std::string& what) {
    if (!mahoqc::math::is_finite(value))
        throw Error(ErrorKind::numerical_failure, what + " is not finite");
    return value;
}

JsonValue spins(JsonValue alpha, JsonValue beta) {
    auto record = JsonValue::object();
    record.add("alpha", std::move(alpha));
    record.add("beta", std::move(beta));
    return record;
}

using Members = std::initializer_list<std::pair<std::string_view, JsonValue>>;
JsonValue object_of(Members members) {
    auto record = JsonValue::object();
    for (const auto& [key, value] : members)
        record.add(key, value);
    return record;
}

// The applied limits and the names of the checks that were not decisive, of the run.
struct CheckSummary {
    static constexpr std::array<std::string_view, 6> names{
        "rdm_trace", "rdm_transition_trace", "rdm_contraction",
        "rdm_spin",  "rdm_energy",           "rdm_eigenvalue"};
    std::array<JsonValue, names.size()> limits;
    std::vector<std::string> undecided;

    CheckSummary() { limits.fill(JsonValue::array()); }
    JsonValue& of(std::string_view name) {
        const auto found = std::find(names.begin(), names.end(), name);
        return limits.at(static_cast<std::size_t>(found - names.begin()));
    }
    void add_undecided(std::string_view check) {
        if (std::find(undecided.begin(), undecided.end(), check) == undecided.end())
            undecided.emplace_back(check);
    }
};

// The checks of one root or pair.
template <mahoqc::RealScalar R> class Checks {
  public:
    Checks(CheckSummary& summary, std::string name, JsonValue subject)
        : summary_(summary), name_(std::move(name)), subject_(std::move(subject)) {}

    const std::string& name() const { return name_; }
    JsonValue take() { return std::move(records_); }

    // A defect that is not above its limit. `threshold` names the member of `thresholds`.
    void defect(std::string_view check, const JsonValue& block, std::string_view threshold,
                const R& value, const std::optional<R>& limit) {
        finite_value(value, text(check, block));
        apply(records_, check, block, threshold, value, limit, limit && !(value <= *limit));
    }
    // An exact zero.
    void zero(std::string_view check, const JsonValue& block, const R& value) {
        finite_value(value, text(check, block));
        if (value != R(0))
            fail(check, block, value, R(0));
        append(records_, check, block, "passed", io::scalar_value(value), io::scalar_value(R(0)));
    }
    void not_applicable(std::string_view check, std::string_view reason) {
        append(records_, check, {}, "not_applicable", {}, {}, reason);
    }

    // The blocks of one condition. Their records precede that of the condition.
    struct Condition {
        std::string_view check;
        JsonValue records = JsonValue::array();
        std::optional<R> lowest{};
        bool undecided = false;
    };
    void eigenvalue(Condition& condition, const JsonValue& block, const R& value,
                    const std::optional<R>& limit) {
        finite_value(value, text(condition.check, block));
        apply(condition.records, condition.check, block, "rdm_eigenvalue", value, limit,
              limit && !(value >= -*limit));
        condition.undecided = condition.undecided || !limit;
        if (!condition.lowest || value < *condition.lowest)
            condition.lowest = value;
    }
    // Appends the records and returns the minimum, null for an empty spectrum.
    JsonValue close(Condition condition) {
        if (!condition.lowest) {
            not_applicable(condition.check, "empty_spectrum");
            return {};
        }
        for (const auto& record : condition.records.elements())
            records_.append(record);
        const JsonValue lowest = io::scalar_value(*condition.lowest);
        if (condition.undecided)
            append(records_, condition.check, {}, "not_decisive", lowest, {}, undecided_reason);
        else
            append(records_, condition.check, {}, "passed", lowest, {});
        return lowest;
    }

    std::string text(std::string_view check, const JsonValue& block) const {
        std::string result = name_ + ", density check " + std::string(check);
        if (!block.is_null())
            for (const auto& member : block.members())
                result += ", " + member.key + " " +
                          (member.value.kind() == JsonKind::string ? member.value.string_value()
                                                                   : member.value.number_text());
        return result;
    }

  private:
    static constexpr std::string_view undecided_reason = "rounding_not_separated";

    [[noreturn]] void fail(std::string_view check, const JsonValue& block, const R& value,
                           const R& limit) const {
        throw Error(ErrorKind::numerical_failure, text(check, block) + ": value " +
                                                      mahoqc::format_decimal(value) + ", limit " +
                                                      mahoqc::format_decimal(limit));
    }
    static void append(JsonValue& records, std::string_view check, const JsonValue& block,
                       std::string_view status, JsonValue value, JsonValue limit,
                       std::string_view reason = {}) {
        records.append(
            object_of({{"check", JsonValue::string(check)},
                       {"block", block},
                       {"status", JsonValue::string(status)},
                       {"value", std::move(value)},
                       {"limit", std::move(limit)},
                       {"reason", reason.empty() ? JsonValue() : JsonValue::string(reason)}}));
    }
    void apply(JsonValue& records, std::string_view check, const JsonValue& block,
               std::string_view threshold, const R& value, const std::optional<R>& limit,
               bool outside) {
        if (!limit) {
            summary_.add_undecided(check);
            append(records, check, block, "not_decisive", io::scalar_value(value), {},
                   undecided_reason);
            return;
        }
        finite_value(*limit, "The limit of " + text(check, block));
        if (outside)
            fail(check, block, value, *limit);
        append(records, check, block, "passed", io::scalar_value(value), io::scalar_value(*limit));
        JsonValue applied = subject_;
        if (threshold == "rdm_eigenvalue")
            applied.add("check", JsonValue::string(check));
        if (!block.is_null())
            for (const auto& member : block.members())
                applied.add(member.key, member.value);
        applied.add("limit", io::scalar_value(*limit));
        summary_.of(threshold).append(std::move(applied));
    }

    CheckSummary& summary_;
    std::string name_;
    JsonValue subject_;
    JsonValue records_ = JsonValue::array();
};

// The labels of the tuples of a spin block in the order of RDM-EQ-024.
std::vector<ci::LabelCode> tuple_labels(const std::vector<ci::LabelCode>& labels, Index order,
                                        Index k_alpha) {
    const Index n = std::ssize(labels);
    std::vector<ci::LabelCode> result(
        static_cast<std::size_t>(rdm::block_dimension(n, order, k_alpha)));
    if (result.empty())
        return result;
    std::array<Index, rdm::maximum_order> tuple{};
    const auto a = static_cast<std::size_t>(k_alpha), all = static_cast<std::size_t>(order);
    // Orbitals increase within each spin.
    const std::function<void(std::size_t, ci::LabelCode)> fill = [&](std::size_t i,
                                                                     ci::LabelCode code) {
        if (i == all) {
            const std::span<const Index> whole(tuple.data(), all);
            result[static_cast<std::size_t>(
                rdm::canonical_position(n, whole.first(a), whole.subspan(a)))] = code;
            return;
        }
        for (Index p = i == 0 || i == a ? 0 : tuple[i - 1] + 1; p < n; ++p) {
            tuple[i] = p;
            fill(i + 1, code ^ labels[static_cast<std::size_t>(p)]);
        }
    };
    fill(0, 0);
    return result;
}

// Every element is finite, and those that RDM-EQ-002 or RDM-EQ-005 forbids are zero.
// The first forbidden element that is not zero is returned.
template <mahoqc::RealScalar R>
R forbidden_element(const rdm::DensityMatrix<R>& density, const std::vector<ci::LabelCode>& labels,
                    const std::string& what) {
    R found(0);
    const auto electrons = density.electrons();
    for (Index k = 0; k <= density.order(); ++k) {
        const bool impossible = k > electrons.alpha || density.order() - k > electrons.beta;
        const auto codes = tuple_labels(labels, density.order(), k);
        const auto block = density.block(k);
        Index position = 0;
        for (std::size_t j = 0; j < codes.size(); ++j)
            for (std::size_t i = 0; i <= j; ++i) {
                const R& element = block(position++);
                finite_value(element, what);
                if (found == R(0) && (impossible || codes[i] != codes[j]))
                    found = element;
            }
    }
    return found;
}

// The files of one density or transition matrix are staged through this: an I/O
// error is one of the output directory.
template <class Action> void with_output(Action action) {
    write_side_car([&] {
        action();
        return JsonValue();
    });
}

template <mahoqc::RealScalar R> class DensityReport {
  public:
    DensityReport(const DensityRequest& request, const ci::OrbitalPartition<R>& part,
                  const ci::ActiveHamiltonian<R>& ham, const io::OutputOptions& output,
                  DensityPlan plan, Index limit)
        : request_(request), part_(part), ham_(ham), output_(output), plan_(std::move(plan)),
          limit_(limit) {}

    const DensityPlan& plan() const { return plan_; }

    // The matrices of the roots of the next label, whose columns are moved here.
    void add_label(std::size_t position, const ci::CiSpace& space, ci::BlockResult<R> result) {
        electrons_ = {space.alpha().electrons(), space.beta().electrons()};
        const Index available = plan_.state + (limit_ - plan_.densities[position]);
        const Index first = std::ssize(roots_), count = result.roots.values.size();
        for (Index k = 0; k < count; ++k)
            roots_.push_back(root(space, result, k, first + k, available));
        if (request_.transitions)
            columns_.push_back({&space, std::move(result.roots.vectors), first});
    }

    // After every label: the transitions, the thresholds and the warning, then the
    // final names of all files.
    JsonValue finish(io::OutputParts& parts) {
        auto record = JsonValue::object();
        record.add("max_order", JsonValue::integer(request_.max_order));
        record.add("electrons", spins(JsonValue::integer(electrons_.alpha),
                                      JsonValue::integer(electrons_.beta)));
        auto& roots = record.add("roots", JsonValue::array());
        for (auto& item : roots_)
            roots.append(std::move(item));
        if (request_.transitions)
            record.add("transitions", transitions());
        for (std::size_t i = 0; i < CheckSummary::names.size(); ++i)
            parts.thresholds.add(CheckSummary::names[i], std::move(summary_.limits[i]));
        if (!summary_.undecided.empty()) {
            std::string text = "The rounding of ";
            text += mahoqc::scalar_traits<R>::name;
            text += " does not decide these density checks at the size of this run: ";
            for (std::size_t i = 0; i < summary_.undecided.size(); ++i)
                text += (i ? ", " : "") + summary_.undecided[i];
            parts.warnings.push_back(text +
                                     ". Their values are reported but not verified; a higher "
                                     "precision may decide them.");
        }
        with_output([&] {
            for (auto& file : files_)
                file.publish();
        });
        return record;
    }

  private:
    struct Columns {
        const ci::CiSpace* space;
        mahoqc::linalg::Matrix<R> vectors;
        Index first;
    };

    const std::vector<ci::LabelCode>& labels(const ci::CiSpace& space) const {
        return space.alpha().orbitals().labels;
    }
    JsonValue label_text(ci::LabelCode code) const {
        return JsonValue::string(label_name(part_, code));
    }

    JsonValue stage(std::initializer_list<std::span<const R>> pieces,
                    std::initializer_list<Index> shape, const std::string& quantity,
                    const std::optional<io::SpinBlockPacking>& packing = {}) {
        with_output([&] {
            files_.push_back(io::stage_side_car<R>({pieces.begin(), pieces.size()},
                                                   {shape.begin(), shape.size()}, "dimensionless",
                                                   quantity, output_, packing));
        });
        return files_.back().description();
    }

    JsonValue root(const ci::CiSpace& space, const ci::BlockResult<R>& result, Index k,
                   Index number, Index available) {
        namespace math = mahoqc::math;
        const Index n = space.alpha().orbital_count(), max_order = request_.max_order;
        const Index determinants = space.dimension();
        Checks<R> checks(summary_, "Root " + std::to_string(number),
                         object_of({{"root", JsonValue::integer(number)}}));
        const auto limit = [&](rdm::RoundingCheck check, Index order, const R& scale = R(1),
                               Index dimension = 0) {
            return rdm::rounding_limit<R>(check, order, determinants, n, electrons_, scale,
                                          dimension);
        };
        const auto densities =
            ci::reduced_densities<R>(space, result.roots.vectors.column(k), max_order, available);
        const auto& one = densities.front();

        auto item = JsonValue::object();
        item.add("root", JsonValue::integer(number));
        item.add("cluster_size", JsonValue::integer(cluster_size(result, k)));
        for (const auto& density : densities)
            checks.zero("structural_zero",
                        object_of({{"order", JsonValue::integer(density.order())}}),
                        forbidden_element(density, labels(space),
                                          checks.name() + ", an element of the density matrix"));

        auto traces = JsonValue::array();
        for (const auto& density : densities)
            for (Index a = 0; a <= density.order(); ++a) {
                const auto block = object_of({{"order", JsonValue::integer(density.order())},
                                              {"k_alpha", JsonValue::integer(a)}});
                const R value =
                    finite_value(rdm::block_trace(density, a), checks.text("trace", block));
                const Index exact = rdm::exact_block_trace(electrons_, density.order(), a);
                if (exact == 0) {
                    checks.zero("trace", block, value);
                } else {
                    const R target = math::from_integer<R>(exact);
                    checks.defect("trace", block, "rdm_trace",
                                  R(math::abs<R>(value - target) / target),
                                  limit(rdm::RoundingCheck::trace, density.order()));
                }
                JsonValue trace = block;
                trace.add("value", io::scalar_value(value));
                trace.add("exact", JsonValue::integer(exact));
                traces.append(std::move(trace));
            }

        auto defects = JsonValue::array();
        if (max_order == 1)
            checks.not_applicable("contraction", "not_requested");
        for (std::size_t j = 1; j < densities.size(); ++j)
            for (const auto& [removed, name] : {std::pair{rdm::RemovedSpin::alpha, "alpha"},
                                                {rdm::RemovedSpin::beta, "beta"},
                                                {rdm::RemovedSpin::summed, "summed"}}) {
                const auto block = object_of({{"order", JsonValue::integer(densities[j].order())},
                                              {"removed_spin", JsonValue::string(name)}});
                const R value = rdm::contraction_defect(rdm::partial_trace(densities[j], removed),
                                                        densities[j - 1]);
                checks.defect("contraction", block, "rdm_contraction", value,
                              limit(rdm::RoundingCheck::contraction, densities[j].order()));
                JsonValue defect = block;
                defect.add("value", io::scalar_value(value));
                defects.append(std::move(defect));
            }

        const auto bar_one = rdm::spin_sum_one(one);
        std::optional<mahoqc::linalg::Tensor4<R>> bar_two;
        if (max_order >= 2)
            bar_two.emplace(rdm::spin_sum_two(densities[1]));
        item.add("natural_occupations", occupations(space, bar_one));
        item.add("traces", std::move(traces));
        item.add("contraction_defects", std::move(defects));
        if (bar_two) {
            const auto spin = [&](std::string_view key, const char* form, const R& value) {
                const auto block = object_of({{"form", JsonValue::string(form)}});
                finite_value(value, checks.text("spin", block));
                checks.defect("spin", block, "rdm_spin",
                              math::abs<R>(value - result.spin_squared(k)),
                              limit(rdm::RoundingCheck::spin, 2));
                return std::pair{key, io::quantity(value, "dimensionless")};
            };
            const auto blocks =
                spin("spin_squared", "spin_blocks", rdm::spin_squared(densities[1], R(1)));
            const std::pair<std::string_view, JsonValue> summed =
                spin("spin_squared_summed", "spin_summed",
                     rdm::spin_squared_summed(electrons_, *bar_two, R(1)));
            const auto [energy, scale] = energy_of(bar_one, *bar_two);
            finite_value(energy, checks.text("energy", {}));
            finite_value(scale, "The scale of " + checks.text("energy", {}));
            const R defect = energy - result.roots.values(k);
            checks.defect("energy", {}, "rdm_energy", math::abs<R>(defect),
                          limit(rdm::RoundingCheck::energy, 2, scale));
            item.add("energy", hartree(energy));
            item.add("energy_defect", hartree(defect));
            item.add(blocks.first, blocks.second);
            item.add(summed.first, summed.second);
        } else {
            for (const auto* check : {"spin", "energy"})
                checks.not_applicable(check, "not_requested");
            for (const auto* key :
                 {"energy", "energy_defect", "spin_squared", "spin_squared_summed"})
                item.add(key, JsonValue());
        }
        item.add("lowest_eigenvalues", conditions(checks, space, densities, limit));
        item.add("checks", checks.take());

        auto files = JsonValue::object();
        const std::string suffix = "_root" + std::to_string(number);
        for (const Index order : request_.write) {
            const std::string name = "ci_rdm" + std::to_string(order);
            const mahoqc::linalg::ConstVectorView<R> values =
                densities[static_cast<std::size_t>(order - 1)].values();
            files.add(name + suffix,
                      stage({{values.data(), static_cast<std::size_t>(values.size())}},
                            {values.size()}, name + suffix, io::SpinBlockPacking{order, n}));
            if (order == 1)
                files.add(name + "_sum" + suffix,
                          stage({{bar_one.data(), static_cast<std::size_t>(n * n)}}, {n, n},
                                name + "_sum" + suffix));
            if (order == 2)
                files.add(name + "_sum" + suffix,
                          stage({{bar_two->data(), static_cast<std::size_t>(bar_two->size())}},
                                {n, n, n, n}, name + "_sum" + suffix));
        }
        item.add("side_cars", std::move(files));
        return item;
    }

    // Adjacent energies of the label within its cluster width.
    static Index cluster_size(const ci::BlockResult<R>& result, Index k) {
        const auto& energies = result.roots.values;
        const auto joined = [&](Index i) -> bool {
            return energies(i + 1) - energies(i) <= result.cluster_tolerance;
        };
        Index first = k, last = k;
        while (first > 0 && joined(first - 1))
            --first;
        while (last + 1 < energies.size() && joined(last))
            ++last;
        return last - first + 1;
    }

    JsonValue occupations(const ci::CiSpace& space, const mahoqc::linalg::Matrix<R>& bar_one) {
        auto result = JsonValue::array();
        for (const auto& orbitals : rdm::natural_orbitals<R>(bar_one.view(), labels(space))) {
            auto values = JsonValue::array();
            for (Index i = 0; i < orbitals.occupations.size(); ++i)
                values.append(io::scalar_value(
                    finite_value(orbitals.occupations(i), "A natural occupation")));
            result.append(object_of({{"label", label_text(orbitals.label)},
                                     {"code", JsonValue::integer(orbitals.label)},
                                     {"occupations", std::move(values)}}));
        }
        return result;
    }

    // RDM-EQ-010 and the sum of the absolute values of its terms.
    std::pair<R, R> energy_of(const mahoqc::linalg::Matrix<R>& one,
                              const mahoqc::linalg::Tensor4<R>& two) const {
        namespace math = mahoqc::math;
        const Index n = one.rows();
        const auto integral = [&](Index p, Index q, Index r, Index s) -> R {
            return ham_.two_body.value(p, q, r, s);
        };
        const R half = R(1) / R(2);
        R scale = math::abs<R>(ham_.core_energy);
        for (Index p = 0; p < n; ++p)
            for (Index q = 0; q < n; ++q) {
                scale += math::abs<R>(ham_.one_body(p, q) * one(p, q));
                for (Index r = 0; r < n; ++r)
                    for (Index s = 0; s < n; ++s)
                        scale += half * math::abs<R>(integral(p, q, r, s) * two(p, r, q, s));
            }
        return {
            rdm::energy<R>(ham_.core_energy, ham_.one_body.view(), integral, one.view(), two, R(1)),
            scale};
    }

    template <class Limit>
    JsonValue conditions(Checks<R>& checks, const ci::CiSpace& space,
                         const std::vector<rdm::DensityMatrix<R>>& densities, const Limit& limit) {
        using Condition = typename Checks<R>::Condition;
        const std::vector<ci::LabelCode>& codes = labels(space);
        const auto& one = densities.front();
        const Index n = one.orbitals();
        // |M|_F / sqrt(d), a lower bound of the spectral norm; the limit takes one if it is less.
        const auto scale = [](const mahoqc::linalg::Matrix<R>& matrix, Index d) -> R {
            R square(0);
            for (Index j = 0; j < d; ++j)
                for (Index i = 0; i < d; ++i)
                    square += matrix(i, j) * matrix(i, j);
            return finite_value<R>(mahoqc::math::sqrt(R(square / mahoqc::math::from_integer<R>(d))),
                                   "The norm of a condition matrix");
        };
        const auto net = [&](Index alpha, Index beta, ci::LabelCode label) {
            return object_of({{"removed_alpha", JsonValue::integer(alpha)},
                              {"removed_beta", JsonValue::integer(beta)},
                              {"label", label_text(label)}});
        };
        auto record = JsonValue::object();
        for (const bool hole : {false, true}) {
            Condition condition{hole ? "one_hole" : "one_particle"};
            for (Index spin = 0; spin < 2; ++spin)
                for (const auto& label : part_.catalogue) {
                    std::vector<Index> members;
                    for (Index p = 0; p < n; ++p)
                        if (codes[static_cast<std::size_t>(p)] == label.code)
                            members.push_back(p);
                    const Index d = std::ssize(members);
                    if (d == 0)
                        continue;
                    mahoqc::linalg::Matrix<R> matrix(d, d);
                    for (Index j = 0; j < d; ++j)
                        for (Index i = 0; i < d; ++i) {
                            const Index upper[]{members[static_cast<std::size_t>(i)] + spin * n};
                            const Index lower[]{members[static_cast<std::size_t>(j)] + spin * n};
                            const R value = one.element(upper, lower);
                            matrix(i, j) = hole ? R(R(i == j ? 1 : 0) - value) : value;
                        }
                    const R norm = scale(matrix, d);
                    const Index sign = hole ? -1 : 1;
                    checks.eigenvalue(condition,
                                      net(spin == 0 ? sign : 0, spin == 0 ? 0 : sign, label.code),
                                      *rdm::lowest_eigenvalue<R>(matrix.view()),
                                      limit(rdm::RoundingCheck::eigenvalue, 1, norm, d));
                }
            const auto name = condition.check;
            record.add(name, checks.close(std::move(condition)));
        }
        constexpr std::array two_index{std::pair{"p", rdm::Condition::p},
                                       std::pair{"q", rdm::Condition::q},
                                       std::pair{"g", rdm::Condition::g}};
        for (const auto& [name, kind] : two_index) {
            if (densities.size() < 2) {
                checks.not_applicable(name, "not_requested");
                record.add(name, JsonValue());
                continue;
            }
            Condition condition{name};
            for (const auto& block : rdm::condition_blocks(kind, codes)) {
                auto matrix = rdm::condition_matrix(block, one, densities[1], R(1));
                const R norm = scale(matrix, block.dimension);
                checks.eigenvalue(condition,
                                  net(block.removed_alpha, block.removed_beta, block.label),
                                  *rdm::lowest_eigenvalue<R>(matrix.view()),
                                  limit(rdm::RoundingCheck::eigenvalue, 2, norm, block.dimension));
            }
            record.add(name, checks.close(std::move(condition)));
        }
        if (!request_.three_index) {
            for (const auto* name : {"t1", "t2", "t2_prime"})
                checks.not_applicable(name, "not_requested");
            return record;
        }
        const auto three = [&](Condition& condition, const rdm::ConditionBlock& block, Index d,
                               const R& norm, const R& value) {
            checks.eigenvalue(condition, net(block.removed_alpha, block.removed_beta, block.label),
                              value, limit(rdm::RoundingCheck::three_index_eigenvalue, 2, norm, d));
        };
        Condition t1{"t1"}, t2{"t2"}, t2_prime{"t2_prime"};
        for (const auto& block : rdm::condition_blocks(rdm::Condition::t1, codes)) {
            auto matrix = rdm::condition_matrix(block, one, densities[1], R(1));
            const R norm = scale(matrix, block.dimension);
            three(t1, block, block.dimension, norm, *rdm::lowest_eigenvalue<R>(matrix.view()));
        }
        // T2 is the leading part of T2'.
        for (const auto& block : rdm::condition_blocks(rdm::Condition::t2_prime, codes)) {
            auto matrix = rdm::condition_matrix(block, one, densities[1], R(1));
            const Index inner = block.dimension - block.border;
            const R whole = scale(matrix, block.dimension);
            const R leading = inner > 0 ? scale(matrix, inner) : R(0);
            const auto lowest = rdm::lowest_t2_eigenvalues<R>(block, matrix.view());
            if (lowest.t2)
                three(t2, block, inner, leading, *lowest.t2);
            three(t2_prime, block, block.dimension, whole, *lowest.t2_prime);
        }
        for (auto* condition : {&t1, &t2, &t2_prime}) {
            const auto name = condition->check;
            record.add(name, checks.close(std::move(*condition)));
        }
        return record;
    }

    JsonValue transitions() {
        auto result = JsonValue::array();
        for (std::size_t i = 0; i < columns_.size(); ++i)
            for (Index r = 0; r < columns_[i].vectors.columns(); ++r)
                for (std::size_t j = i; j < columns_.size(); ++j)
                    for (Index t = j == i ? r + 1 : 0; t < columns_[j].vectors.columns(); ++t)
                        result.append(pair(columns_[i], r, columns_[j], t, i == j));
        return result;
    }

    JsonValue pair(const Columns& left, Index r, const Columns& right, Index t, bool same) {
        namespace math = mahoqc::math;
        const Index bra = left.first + r, ket = right.first + t;
        const auto x = left.vectors.column(r), y = right.vectors.column(t);
        Checks<R> checks(
            summary_, "Roots " + std::to_string(bra) + " and " + std::to_string(ket),
            object_of({{"bra", JsonValue::integer(bra)}, {"ket", JsonValue::integer(ket)}}));
        const rdm::TransitionMatrix<R> matrix =
            ci::transition_density<R>(*left.space, x, *right.space, y);
        const Index n = matrix.orbitals();
        const std::vector<ci::LabelCode>& codes = labels(*left.space);
        const ci::LabelCode change = left.space->target() ^ right.space->target();
        // Orthogonal by label, otherwise measured.
        R overlap(0);
        if (same)
            for (Index i = 0; i < x.size(); ++i)
                overlap += x(i) * y(i);
        finite_value(overlap, checks.name() + ", the overlap");

        R forbidden(0);
        std::array<R, 2> norms{R(0), R(0)}, trace{R(0), R(0)};
        const std::array populations{electrons_.alpha, electrons_.beta};
        for (std::size_t s = 0; s < 2; ++s) {
            const auto spin = s == 0 ? rdm::Spin::alpha : rdm::Spin::beta;
            const auto block = matrix.block(spin);
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p) {
                    const R element = finite_value(
                        block(p, q), checks.name() + ", an element of the transition matrix");
                    norms[s] += element * element;
                    const bool allowed =
                        populations[s] > 0 && (codes[static_cast<std::size_t>(p)] ^
                                               codes[static_cast<std::size_t>(q)]) == change;
                    if (forbidden == R(0) && !allowed)
                        forbidden = element;
                }
            norms[s] = finite_value<R>(math::sqrt(norms[s]), checks.name() + ", a Frobenius norm");
            trace[s] = matrix.trace(spin);
        }
        checks.zero("structural_zero", {}, forbidden);
        const std::optional<R> limit = ci::transition_trace_limit<R>(*left.space, *right.space);
        for (std::size_t s = 0; s < 2; ++s) {
            const auto block = object_of({{"spin", JsonValue::string(s == 0 ? "alpha" : "beta")}});
            finite_value(trace[s], checks.text("transition_trace", block));
            if (populations[s] == 0)
                checks.zero("transition_trace", block, trace[s]);
            else
                checks.defect(
                    "transition_trace", block, "rdm_transition_trace",
                    math::abs<R>(trace[s] - math::from_integer<R>(populations[s]) * overlap),
                    limit);
        }
        const auto alpha = matrix.block(rdm::Spin::alpha), beta = matrix.block(rdm::Spin::beta);
        const std::size_t size = static_cast<std::size_t>(n * n);
        JsonValue file =
            stage({{alpha.data(), size}, {beta.data(), size}}, {n, n, 2},
                  "ci_trdm1_root" + std::to_string(bra) + "_root" + std::to_string(ket));
        return object_of(
            {{"bra", JsonValue::integer(bra)},
             {"ket", JsonValue::integer(ket)},
             {"trace", spins(io::scalar_value(trace[0]), io::scalar_value(trace[1]))},
             {"overlap", io::scalar_value(overlap)},
             {"frobenius_norm", spins(io::scalar_value(norms[0]), io::scalar_value(norms[1]))},
             {"checks", checks.take()},
             {"side_car", std::move(file)}});
    }

    const DensityRequest& request_;
    const ci::OrbitalPartition<R>& part_;
    const ci::ActiveHamiltonian<R>& ham_;
    const io::OutputOptions& output_;
    DensityPlan plan_;
    Index limit_;
    rdm::Electrons electrons_;
    CheckSummary summary_;
    std::vector<JsonValue> roots_;
    std::vector<Columns> columns_;
    std::vector<io::StagedSideCar> files_;
};

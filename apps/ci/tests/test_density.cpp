// M8 part E. mahoqc-ci with two additions, neither of them in the installed program:
//   unit           a density report over a model Hamiltonian whose solution is altered,
//                  so that decisive checks fail (docs/design/rdm.md, "Checks and
//                  tolerances" and "Publication");
//   anything else  the program itself, in which the n-th call of write, close or rename
//                  by the side-car writer fails if MAHOQC_TEST_FAULT is <call>:<n>. The
//                  linker redirects the three calls (--wrap). For each label that is
//                  solved, a line with its determinants, its roots and the bytes left to
//                  the solver is appended to the file MAHOQC_TEST_BUDGETS, if that is set.
// The arguments of the limits and of the solver are observed by functions of this file,
// which call the real ones with the same arguments.
#include "mahoqc/ci/density.hpp"
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/rdm/limits.hpp"
#include "mahoqc/rdm/memory.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdlib>
#include <fstream>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
// One call of rdm::rounding_limit, or of ci::transition_trace_limit in its terms.
template <mahoqc::RealScalar R> struct LimitCall {
    mahoqc::rdm::RoundingCheck check;
    mahoqc::Index order, determinants, orbitals;
    mahoqc::rdm::Electrons electrons;
    R scale;
    mahoqc::Index dimension;
};
template <mahoqc::RealScalar R> std::vector<LimitCall<R>> limit_calls;
} // namespace

namespace mahoqc::rdm {
template <RealScalar R>
std::optional<R> observed_rounding_limit(RoundingCheck check, Index order, Index determinants,
                                         Index orbitals, Electrons electrons, const R& scale,
                                         Index dimension) {
    limit_calls<R>.push_back({check, order, determinants, orbitals, electrons, scale, dimension});
    return rounding_limit<R>(check, order, determinants, orbitals, electrons, scale, dimension);
}
} // namespace mahoqc::rdm
namespace mahoqc::ci {
template <RealScalar R>
std::optional<R> observed_transition_trace_limit(const CiSpace& bra, const CiSpace& ket) {
    limit_calls<R>.push_back({rdm::RoundingCheck::transition_trace,
                              1,
                              std::max(bra.dimension(), ket.dimension()),
                              bra.alpha().orbital_count(),
                              {ket.alpha().electrons(), ket.beta().electrons()},
                              R(1),
                              0});
    return transition_trace_limit<R>(bra, ket);
}
} // namespace mahoqc::ci

namespace {
namespace ci = mahoqc::ci;
using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::io::throw_invalid_input;
#include "../plan.hpp"

// The call of main.cpp has options that are not const, so it prefers this overload to the
// function of plan.hpp.
template <mahoqc::RealScalar R>
ci::BlockResult<R> solve(const ci::CiSpace& space, const ci::ActiveHamiltonian<R>& ham,
                         ci::SolverOptions<R>& options, Index states,
                         const std::optional<ci::AngularRoute<R>>& route, Budget budget) {
    if (const char* name = std::getenv("MAHOQC_TEST_BUDGETS"))
        std::ofstream(name, std::ios::app)
            << space.dimension() << ' ' << options.roots << ' ' << budget.remaining << '\n';
    return solve<R>(space, ham, std::as_const(options), states, route, budget);
}
} // namespace

#define main mahoqc_ci_main
#define rounding_limit observed_rounding_limit
#define transition_trace_limit observed_transition_trace_limit
#include "../main.cpp"
#undef main
#undef rounding_limit
#undef transition_trace_limit

#include <cerrno>
#include <cstdio>
#include <cstring>
#include <functional>
#include <stdexcept>

#include <unistd.h>

namespace {
bool fails(const char* call) {
    static const std::string fault = [] {
        const char* value = std::getenv("MAHOQC_TEST_FAULT");
        return std::string(value ? value : "");
    }();
    static int calls = 0;
    const auto colon = fault.find(':');
    return colon != std::string::npos && fault.compare(0, colon, call) == 0 &&
           ++calls == std::stoi(fault.substr(colon + 1));
}
int written = -1; // the last file that was written; other files are only read
} // namespace

extern "C" {
ssize_t __real_write(int, const void*, size_t);
int __real_close(int);
int __real_rename(const char*, const char*);
ssize_t __wrap_write(int file, const void* bytes, size_t count) {
    written = file;
    if (fails("write")) {
        errno = ENOSPC;
        return -1;
    }
    return __real_write(file, bytes, count);
}
int __wrap_close(int file) {
    const int status = __real_close(file);
    if (file == written && fails("close")) {
        errno = EIO;
        return -1;
    }
    return status;
}
int __wrap_rename(const char* from, const char* to) {
    if (fails("rename")) {
        errno = EACCES;
        return -1;
    }
    return __real_rename(from, to);
}
}

namespace {
// The two nonfinite values, without the numeric limits of a real type.
template <mahoqc::RealScalar R> R infinite() { return mahoqc::scalar_traits<R>::largest() * R(2); }
template <mahoqc::RealScalar R> R undefined() { return infinite<R>() - infinite<R>(); }

void require(bool condition, const std::string& what) {
    if (!condition)
        throw std::runtime_error(what);
}
// The message of the numerical failure of `action`, which has no location.
std::string failure(const std::function<void()>& action) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == ErrorKind::numerical_failure && error.location().empty(),
                error.what());
        return error.what();
    }
    throw std::runtime_error("a failure was not reported");
}
void require_text(const std::string& message, std::initializer_list<const char*> parts) {
    for (const auto* part : parts)
        require(message.find(part) != std::string::npos,
                "'" + message + "' does not contain '" + part + "'");
}

// A model Hamiltonian; without arguments three orbitals with the labels A, B, A and a
// singlet of one electron of each spin.
template <mahoqc::RealScalar R> struct Model {
    ci::ActiveOrbitals orbitals;
    rdm::Electrons electrons;
    Index twice_spin;
    ci::StringSpace alpha, beta;
    ci::OrbitalPartition<R> part{};
    std::optional<ci::DenseTwoElectron<R>> two;
    std::optional<ci::ActiveHamiltonian<R>> ham;
    ci::SolverOptions<R> options{ci::Solver::dense, 2};
    std::vector<ci::CiSpace> spaces;

    explicit Model(const std::vector<ci::LabelCode>& labels = {0, 1, 0},
                   rdm::Electrons populations = {1, 1}, Index spin = 0)
        : orbitals{std::vector(labels.size(), ci::OrbitalClass::active), labels, {0, 1}},
          electrons(populations), twice_spin(spin), alpha(orbitals, electrons.alpha),
          beta(orbitals, electrons.beta) {
        const Index n = std::ssize(labels);
        const auto code = [&](Index p) { return labels[static_cast<std::size_t>(p)]; };
        part.model = ci::Model::fci;
        part.catalogue = {{"A", 0}, {"B", 1}};
        const auto pair = [](Index p, Index q) -> Index { return p * (p + 1) / 2 + q; };
        const Index pairs = pair(n, 0);
        mahoqc::linalg::Vector<R> unique(pairs * (pairs + 1) / 2);
        for (Index p = 0; p < n; ++p)
            for (Index q = 0; q <= p; ++q)
                for (Index r = 0; r <= p; ++r)
                    for (Index s = 0; s <= r; ++s) {
                        const Index i = pair(p, q), j = pair(r, s);
                        const bool odd = (code(p) ^ code(q) ^ code(r) ^ code(s)) != 0;
                        if (j <= i)
                            unique(i * (i + 1) / 2 + j) =
                                odd ? R(0) : R(p == q && r == s ? 8 - p - r : 1) / R(16);
                    }
        two.emplace(n, unique.view());
        mahoqc::linalg::Matrix<R> one(n, n);
        for (Index p = 0; p < n; ++p)
            for (Index q = 0; q < n; ++q)
                one(p, q) = p == q ? R(3 * p - 5) / R(4) : code(p) == code(q) ? R(1) / R(8) : R(0);
        ham.emplace(ci::ActiveHamiltonian<R>{R(1) / R(2), std::move(one), *two});
        for (const ci::LabelCode target : {0U, 1U})
            spaces.emplace_back(alpha, beta, ci::Model::fci, twice_spin, target);
    }
    ci::BlockResult<R> result(std::size_t label) const {
        return solve<R>(spaces[label], *ham, options,
                        ci::count_states(spaces[label], twice_spin).spin_states, std::nullopt,
                        Budget{Index{1} << 30});
    }
    DensityReport<R> report(const DensityRequest& request, const io::OutputOptions& output) const {
        std::vector<PlannedLabel> labels;
        for (const auto& space : spaces)
            labels.push_back({&space, 2, ci::count_states(space, twice_spin).spin_states});
        constexpr Index limit = Index{1} << 30;
        return DensityReport<R>(request, part, *ham, output,
                                plan_densities<R>(request, orbitals, electrons, labels, options,
                                                  std::nullopt, 0, limit),
                                limit);
    }
};

std::vector<std::string> names(const std::filesystem::path& directory) {
    std::vector<std::string> result;
    for (const auto& entry : std::filesystem::directory_iterator(directory))
        result.push_back(entry.path().filename().string());
    std::sort(result.begin(), result.end());
    return result;
}

template <mahoqc::RealScalar R> void decisive_failures() {
    const Model<R> model;
    const DensityRequest request{2, {1, 2}, true, true};
    io::OutputOptions output;
    output.prefix = "run";
    output.directory = "unit";
    std::filesystem::create_directory(output.directory);
    const std::filesystem::path old = output.directory / "run.ci_rdm1_root0.bin";
    std::ofstream(old) << "earlier";
    // The first label is accepted and staged; the solution of the second one is altered.
    const auto altered = [&](const std::function<void(ci::BlockResult<R>&)>& alter) {
        const auto message = failure([&] {
            auto report = model.report(request, output);
            report.add_label(0, model.spaces[0], model.result(0));
            require(names(output.directory).size() == 9, "the staged files");
            auto result = model.result(1);
            alter(result);
            report.add_label(1, model.spaces[1], std::move(result));
        });
        require(names(output.directory) == std::vector<std::string>{"run.ci_rdm1_root0.bin"},
                "a failure left files");
        std::string text;
        std::ifstream(old) >> text;
        require(text == "earlier", "a failure replaced a file");
        return message;
    };
    require_text(altered([](auto& r) {
                     for (Index i = 0; i < r.roots.vectors.rows(); ++i)
                         r.roots.vectors(i, 1) *= R(1) + R(1) / R(256);
                 }),
                 {"Root 3, density check trace, order 1, k_alpha 0: value ", ", limit "});
    require_text(altered([](auto& r) { r.roots.values(0) += R(1) / R(4096); }),
                 {"Root 2, density check energy: value ", ", limit "});
    require_text(altered([](auto& r) { r.spin_squared(0) = R(2); }),
                 {"Root 2, density check spin, form spin_blocks: value ", ", limit "});
    require_text(altered([](auto& r) { r.roots.vectors(0, 0) = undefined<R>(); }),
                 {"Root 2", "is not finite"});

    // Unaltered: the groups of energies stay within a label, then the files appear.
    auto report = model.report(request, output);
    for (std::size_t label = 0; label < 2; ++label) {
        auto result = model.result(label);
        require(result.roots.values.size() == 2, "two roots for each label");
        result.cluster_tolerance = label == 0 ? R(100) : R(0);
        report.add_label(label, model.spaces[label], std::move(result));
    }
    std::string text;
    std::ifstream(old) >> text;
    require(text == "earlier", "a file was replaced before the last check");
    io::OutputParts parts;
    parts.thresholds = JsonValue::object();
    const auto record = report.finish(parts);
    const auto& roots = record.find("roots")->elements();
    for (std::size_t r = 0; r < 4; ++r)
        require(roots[r].find("cluster_size")->number_text() == (r < 2 ? "2" : "1"),
                "the size of a group of energies");
    // Four files of each root and one of each pair.
    require(record.find("transitions")->elements().size() == 6 &&
                names(output.directory).size() == 4 * 4 + 6,
            "the published files");
}

template <mahoqc::RealScalar R> void check_records() {
    CheckSummary summary;
    const auto subject = object_of({{"root", JsonValue::integer(5)}});
    const auto block = object_of({{"removed_alpha", JsonValue::integer(1)}});
    Checks<R> checks(summary, "Root 5", subject);
    const R limit = R(1) / R(1024), above = R(1) / R(512);
    // Both signs of the inequality, equality included.
    checks.defect("contraction", block, "rdm_contraction", limit, limit);
    require_text(
        failure([&] { checks.defect("contraction", block, "rdm_contraction", above, limit); }),
        {"Root 5, density check contraction, removed_alpha 1: value "});
    typename Checks<R>::Condition condition{"g"};
    checks.eigenvalue(condition, block, R(-limit), limit);
    require_text(failure([&] { checks.eigenvalue(condition, block, R(-above), limit); }),
                 {"density check g, removed_alpha 1: value -"});
    require_text(failure([&] {
                     checks.zero("structural_zero", {},
                                 mahoqc::scalar_traits<R>::smallest_normal());
                 }),
                 {"Root 5, density check structural_zero: value "});
    for (const R& bad : {R(undefined<R>()), R(infinite<R>())}) {
        failure([&] { checks.defect("energy", {}, "rdm_energy", bad, std::nullopt); });
        failure([&] { checks.eigenvalue(condition, block, bad, std::nullopt); });
        failure([&] { checks.zero("structural_zero", {}, bad); });
    }
    // Without a limit neither a perfect nor an absurd value decides anything.
    checks.defect("spin", block, "rdm_spin", R(0), std::nullopt);
    checks.defect("spin", block, "rdm_spin", R(1000), std::nullopt);
    checks.eigenvalue(condition, block, R(-1000), std::nullopt);
    checks.eigenvalue(condition, block, R(3), limit);
    const auto lowest = checks.close(std::move(condition));
    require(lowest.number_text() == io::scalar_value(R(-1000)).number_text(), "the minimum");
    require(checks.close({"t1"}).is_null(), "the minimum of an empty spectrum");
    const auto records = checks.take();
    std::vector<std::string> states;
    for (const auto& record : records.elements()) {
        const auto& status = record.find("status")->string_value();
        const JsonValue& reason = *record.find("reason");
        states.push_back(record.find("check")->string_value() + " " + status + " " +
                         (reason.is_null() ? "-" : reason.string_value()));
        require(record.find("limit")->is_null() ==
                    (status != "passed" || record.find("block")->is_null()),
                "the limit of a record");
    }
    const std::string undecided = " not_decisive rounding_not_separated";
    require(states == std::vector<std::string>{"contraction passed -", "spin" + undecided,
                                               "spin" + undecided, "g passed -", "g" + undecided,
                                               "g passed -", "g" + undecided,
                                               "t1 not_applicable empty_spectrum"},
            "the states of the records");
    require(summary.undecided == std::vector<std::string>{"spin", "g"}, "the undecided checks");
    require(summary.of("rdm_eigenvalue").elements().size() == 2 &&
                summary.of("rdm_contraction").elements().size() == 1 &&
                summary.of("rdm_spin").elements().empty(),
            "the applied limits");
}

// Each kind of forbidden element is found: by RDM-EQ-005 (labels) and by RDM-EQ-002
// (electrons of one spin); an allowed one is not.
template <mahoqc::RealScalar R> void forbidden_elements() {
    const std::vector<ci::LabelCode> labels{0, 1};
    // Two orbitals, order 1: each block holds (0,0), (0,1), (1,1); beta has no electron.
    const auto found = [&](Index k_alpha, Index position, R value) {
        rdm::DensityMatrix<R> density(1, 2, {1, 0}, labels);
        density.block(k_alpha)(position) = value;
        return forbidden_element(density, labels, "elements");
    };
    require(found(1, 0, R(3)) == R(0) && found(1, 2, R(3)) == R(0), "allowed elements");
    require(found(1, 1, R(3)) == R(3), "an element between labels");
    require(found(0, 0, R(3)) == R(3), "an element of a spin without electrons");
    try {
        found(1, 1, infinite<R>());
    } catch (const mahoqc::Error& error) {
        require(error.kind() == mahoqc::ErrorKind::numerical_failure, "the kind of a nonfinite");
        return;
    }
    throw std::runtime_error("a nonfinite element was accepted");
}
// A vector of determinants by bit pattern: alpha orbital p is bit p, beta orbital p is bit
// n + p, and the operators of the lower bits stand first. The matrices below come from
// operators applied one at a time, not from any matrix of the program.
template <mahoqc::RealScalar R> using State = std::map<unsigned, R>;
struct Ladder {
    Index mode;
    bool creates;
};
using Operators = std::vector<Ladder>; // a product, written from left to right

template <mahoqc::RealScalar R> State<R> act(const Operators& operators, State<R> state) {
    for (auto op = operators.rbegin(); op != operators.rend(); ++op) {
        const unsigned bit = 1U << op->mode;
        State<R> image;
        for (const auto& [pattern, value] : state)
            if (((pattern & bit) != 0) != op->creates)
                image[pattern ^ bit] = std::popcount(pattern & (bit - 1)) % 2 ? R(-value) : value;
        state = std::move(image);
    }
    return state;
}
template <mahoqc::RealScalar R> R overlap_of(const State<R>& bra, const State<R>& ket) {
    R sum(0);
    for (const auto& [pattern, value] : ket)
        if (const auto found = bra.find(pattern); found != bra.end())
            sum += found->second * value;
    return sum;
}
template <mahoqc::RealScalar R>
State<R> state_of(const ci::CiSpace& space, mahoqc::linalg::ConstVectorView<R> vector) {
    const auto pattern = [](const ci::StringSpace& strings, Index string) {
        unsigned bits = 0;
        for (const Index p : strings.occupied(string))
            bits |= 1U << p;
        return bits;
    };
    const auto first = [](const ci::StringSpace& strings, Index group) -> Index {
        return strings.groups()[static_cast<std::size_t>(group)].first;
    };
    const auto n = static_cast<unsigned>(space.alpha().orbital_count());
    State<R> state;
    for (const auto& block : space.blocks())
        for (Index b = 0; b < block.columns; ++b)
            for (Index a = 0; a < block.rows; ++a)
                state[pattern(space.alpha(), first(space.alpha(), block.alpha_group) + a) |
                      pattern(space.beta(), first(space.beta(), block.beta_group) + b) << n] =
                    vector(block.offset + a + block.rows * b);
    return state;
}

// The limits that the report of one root must ask for: by the name of the record, the
// arguments of rdm::rounding_limit.
template <mahoqc::RealScalar R> using Expected = std::map<std::string, LimitCall<R>>;

// The rows of a condition matrix, NOT-EQ-011 and RDM-EQ-017 to RDM-EQ-021. `both` adds the
// product in the other order, but not for the border of T2'.
struct Row {
    Operators operators;
    bool both = false;
};
std::vector<Row> condition_rows(const std::string& name, Index modes) {
    std::vector<Row> rows;
    for (Index p = 0; p < modes; ++p) {
        if (name == "one_particle" || name == "one_hole" || name == "t2_prime")
            rows.push_back({{{p, name == "one_hole"}}});
        for (Index q = 0; q < modes; ++q) {
            if ((name == "p" || name == "q") && p < q)
                rows.push_back({{{q, name == "q"}, {p, name == "q"}}});
            if (name == "g")
                rows.push_back({{{p, true}, {q, false}}});
            for (Index r = q + 1; r < modes; ++r) {
                if (name == "t1" && p < q)
                    rows.push_back({{{r, false}, {q, false}, {p, false}}, true});
                if (name == "t2" || name == "t2_prime")
                    rows.push_back({{{p, true}, {r, false}, {q, false}}, true});
            }
        }
    }
    return rows;
}

template <mahoqc::RealScalar R>
void expect_conditions(Expected<R>& expected, const LimitCall<R>& call,
                       const std::vector<ci::LabelCode>& labels, const State<R>& state) {
    const Index n = call.orbitals;
    for (const std::string name :
         {"one_particle", "one_hole", "p", "q", "g", "t1", "t2", "t2_prime"}) {
        std::map<std::string, std::vector<std::pair<State<R>, State<R>>>> blocks;
        for (const auto& row : condition_rows(name, 2 * n)) {
            std::array<Index, 2> removed{0, 0};
            ci::LabelCode code = 0;
            Operators adjoint;
            for (const auto& [mode, creates] : row.operators) {
                removed[mode < n ? 0 : 1] += creates ? -1 : 1;
                code ^= labels[static_cast<std::size_t>(mode % n)];
                adjoint.insert(adjoint.begin(), {mode, !creates});
            }
            blocks[name + " removed_alpha " + std::to_string(removed[0]) + " removed_beta " +
                   std::to_string(removed[1]) + " label " + (code ? "B" : "A")]
                .push_back(
                    {act(row.operators, state), row.both ? act(adjoint, state) : State<R>{}});
        }
        const bool one = name.starts_with("one"), three = name.starts_with("t");
        for (const auto& [key, rows] : blocks) {
            R square(0);
            for (const auto& [left, left_adjoint] : rows)
                for (const auto& [right, right_adjoint] : rows) {
                    const R element =
                        overlap_of(left, right) + overlap_of(right_adjoint, left_adjoint);
                    square += element * element;
                }
            LimitCall<R> item = call;
            item.check =
                three ? rdm::RoundingCheck::three_index_eigenvalue : rdm::RoundingCheck::eigenvalue;
            item.order = one ? 1 : 2;
            item.dimension = std::ssize(rows);
            item.scale =
                mahoqc::math::sqrt(R(square / mahoqc::math::from_integer<R>(item.dimension)));
            expected.emplace(key, item);
        }
    }
}

template <mahoqc::RealScalar R>
Expected<R> expected_limits(const Model<R>& model, const ci::CiSpace& space,
                            const State<R>& state) {
    using Check = rdm::RoundingCheck;
    const Index n = std::ssize(model.orbitals.labels);
    const auto [alpha, beta] = model.electrons;
    const LimitCall<R> call{Check::trace, 1, space.dimension(), n, model.electrons, R(1), 0};
    Expected<R> expected;
    const auto add = [&](const std::string& key, Check check, Index order, const R& scale) {
        LimitCall<R> item = call;
        item.check = check;
        item.order = order;
        item.scale = scale;
        expected.emplace(key, item);
    };
    for (Index order = 1; order <= 4; ++order) {
        const std::string name = " order " + std::to_string(order);
        // Only the blocks with enough electrons of each spin: the others are exact zeros.
        for (Index k = 0; k <= order; ++k)
            if (k <= alpha && order - k <= beta)
                add("trace" + name + " k_alpha " + std::to_string(k), Check::trace, order, R(1));
        for (const char* spin : {"alpha", "beta", "summed"})
            if (order > 1)
                add("contraction" + name + " removed_spin " + spin, Check::contraction, order,
                    R(1));
    }
    for (const char* form : {"spin_blocks", "spin_summed"})
        add(std::string("spin form ") + form, Check::spin, 2, R(1));

    // The absolute sum of the energy: core, one-body and half of the two-body terms.
    const auto element = [&](const Operators& upper, const Operators& lower) {
        return overlap_of(act(upper, state), act(lower, state));
    };
    R scale = mahoqc::math::abs(model.ham->core_energy);
    for (Index p = 0; p < n; ++p)
        for (Index q = 0; q < n; ++q) {
            R one(0);
            for (const Index s : {Index{0}, n})
                one += element({{p + s, false}}, {{q + s, false}});
            scale += mahoqc::math::abs(R(model.ham->one_body(p, q) * one));
            for (Index r = 0; r < n; ++r)
                for (Index s = 0; s < n; ++s) {
                    R two(0);
                    for (const Index x : {Index{0}, n})
                        for (const Index y : {Index{0}, n})
                            two += element({{r + y, false}, {p + x, false}},
                                           {{s + y, false}, {q + x, false}});
                    scale +=
                        mahoqc::math::abs(R(model.ham->two_body.value(p, q, r, s) * two)) / R(2);
                }
        }
    add("energy", Check::energy, 2, scale);
    expect_conditions(expected, call, model.orbitals.labels, state);
    return expected;
}

std::string text_of(const JsonValue& value) {
    return value.kind() == JsonKind::string ? value.string_value() : value.number_text();
}
// The name of a record, or of an entry of `thresholds` without its root or pair.
std::string name_of(std::string name, const JsonValue& members) {
    if (!members.is_null())
        for (const auto& [key, value] : members.members()) {
            if (key == "check")
                name = value.string_value();
            else if (key != "limit" && key != "root" && key != "bra" && key != "ket")
                name += " " + key + " " + text_of(value);
        }
    return name;
}

// Two values of a scale from two orders of summation: a chosen allowance for rounding, 5e-4
// in binary32. Every other argument is compared exactly.
template <mahoqc::RealScalar R> bool close_to(const R& a, const R& b) {
    return mahoqc::math::abs(R(a - b)) <=
           R(4096) * mahoqc::scalar_traits<R>::epsilon() * mahoqc::math::max(R(1), b);
}

// The arguments of every limit, and the limits of the records and of `thresholds`.
template <mahoqc::RealScalar R> void limits_of_a_report() {
    using Check = rdm::RoundingCheck;
    // 28 and 22 determinants. Four alpha and three beta electrons give nonzero traces of
    // order 4 for every k_alpha but 0, and a norm above one to a block of G.
    const Model<R> model({0, 1, 0, 0, 0}, {4, 3}, 1);
    require(model.spaces[0].dimension() == 28 && model.spaces[1].dimension() == 22,
            "the determinants of the labels");
    const DensityRequest request{4, {}, true, true};
    io::OutputOptions output;
    output.prefix = "run";
    output.directory = std::string("limits-") + std::string(mahoqc::scalar_traits<R>::name);
    std::filesystem::create_directory(output.directory);
    auto report = model.report(request, output);
    std::vector<Expected<R>> expected;
    std::vector<Index> owner;
    const auto before = [](const LimitCall<R>& a, const LimitCall<R>& b) {
        return std::tie(a.check, a.order, a.dimension, a.scale) <
               std::tie(b.check, b.order, b.dimension, b.scale);
    };
    const auto compare = [&](std::vector<LimitCall<R>> wanted) -> void {
        auto calls = std::exchange(limit_calls<R>, {});
        std::sort(calls.begin(), calls.end(), before);
        std::sort(wanted.begin(), wanted.end(), before);
        require(calls.size() == wanted.size(),
                "the number of limits: " + std::to_string(calls.size()) + ", expected " +
                    std::to_string(wanted.size()));
        for (std::size_t i = 0; i < calls.size(); ++i) {
            const auto &a = calls[i], &b = wanted[i];
            const auto text = [](const LimitCall<R>& c) -> std::string {
                std::string result = "check " + std::to_string(static_cast<int>(c.check));
                for (const Index value : {c.order, c.determinants, c.orbitals, c.electrons.alpha,
                                          c.electrons.beta, c.dimension})
                    result += " " + std::to_string(value);
                return result + " scale " + mahoqc::format_decimal(c.scale);
            };
            const bool scaled = a.check == Check::energy || a.check == Check::eigenvalue ||
                                a.check == Check::three_index_eigenvalue;
            require(a.check == b.check && a.order == b.order && a.determinants == b.determinants &&
                        a.orbitals == b.orbitals && a.electrons.alpha == b.electrons.alpha &&
                        a.electrons.beta == b.electrons.beta && a.dimension == b.dimension &&
                        (scaled ? close_to(a.scale, b.scale) : a.scale == b.scale),
                    "the arguments of a limit: " + text(a) + ", expected " + text(b));
        }
    };
    limit_calls<R>.clear();
    for (std::size_t label = 0; label < 2; ++label) {
        auto result = model.result(label);
        std::vector<LimitCall<R>> wanted;
        for (Index k = 0; k < 2; ++k) {
            expected.push_back(expected_limits<R>(
                model, model.spaces[label],
                state_of<R>(model.spaces[label], result.roots.vectors.column(k))));
            owner.push_back(model.spaces[label].dimension());
            R largest(0);
            for (const auto& [name, call] : expected.back()) {
                wanted.push_back(call);
                if (name.starts_with("g "))
                    largest = mahoqc::math::max(largest, call.scale);
            }
            // Below one the floor of the limit would hide the scale.
            require(largest > R(11) / R(10), "no block of G has a scale above one");
        }
        report.add_label(label, model.spaces[label], std::move(result));
        compare(std::move(wanted));
    }
    io::OutputParts parts;
    parts.thresholds = JsonValue::object();
    const auto record = report.finish(parts);
    const auto pair_call = [&](std::size_t bra, std::size_t ket) {
        return LimitCall<R>{Check::transition_trace,
                            1,
                            std::max(owner[bra], owner[ket]),
                            5,
                            model.electrons,
                            R(1),
                            0};
    };
    const auto& pairs = record.find("transitions")->elements();
    require(pairs.size() == 6, "six pairs");
    std::vector<LimitCall<R>> wanted;
    for (std::size_t bra = 0; bra < 4; ++bra)
        for (std::size_t ket = bra + 1; ket < 4; ++ket)
            wanted.push_back(pair_call(bra, ket));
    compare(std::move(wanted));

    // The records of one root or pair against the real function. `applied` is what
    // `thresholds` must hold.
    std::map<std::string, std::string> applied;
    const auto check_records = [&](const std::string& subject, const JsonValue& records,
                                   const Expected<R>& calls) {
        std::size_t seen = 0;
        for (const auto& item : records.elements()) {
            const std::string name =
                name_of(item.find("check")->string_value(), *item.find("block"));
            const auto& status = item.find("status")->string_value();
            const JsonValue& shown = *item.find("limit");
            const auto found = calls.find(name);
            if (found == calls.end()) {
                // A structural zero, the exact trace of a spin block, or a whole condition.
                const bool zero = name.starts_with("structural_zero") || name.starts_with("trace");
                require(zero
                            ? status == "passed" && mahoqc::parse_decimal<R>(text_of(shown)) == R(0)
                            : item.find("block")->is_null() && shown.is_null(),
                        "the limit of " + subject + name);
                continue;
            }
            ++seen;
            const LimitCall<R>& call = found->second;
            const auto limit =
                rdm::rounding_limit<R>(call.check, call.order, call.determinants, call.orbitals,
                                       call.electrons, call.scale, call.dimension);
            if (!limit) {
                require(shown.is_null() && status == "not_decisive", "undecided " + name);
                continue;
            }
            require(status == "passed" && !shown.is_null(), "decided " + name);
            const std::string digits = text_of(shown);
            // Well below one the scale does not enter, and the digits must be the same.
            const bool scaled = call.scale > R(9) / R(10);
            require(scaled ? close_to(mahoqc::parse_decimal<R>(digits), *limit)
                           : digits == text_of(io::scalar_value(*limit)),
                    "the limit of " + subject + name + ": " + digits + ", expected " +
                        mahoqc::format_decimal(*limit));
            require(applied.emplace(subject + name, digits).second, "a repeated " + name);
        }
        require(seen == calls.size(), "the records of " + subject);
    };
    const auto& roots = record.find("roots")->elements();
    require(roots.size() == 4, "four roots");
    for (std::size_t r = 0; r < 4; ++r)
        check_records("root " + std::to_string(r) + " ", *roots[r].find("checks"), expected[r]);
    std::size_t position = 0;
    for (std::size_t bra = 0; bra < 4; ++bra)
        for (std::size_t ket = bra + 1; ket < 4; ++ket)
            check_records("bra " + std::to_string(bra) + " ket " + std::to_string(ket) + " ",
                          *pairs[position++].find("checks"),
                          {{"transition_trace spin alpha", pair_call(bra, ket)},
                           {"transition_trace spin beta", pair_call(bra, ket)}});
    std::map<std::string, std::string> listed;
    for (const auto& member : parts.thresholds.members())
        for (const auto& entry : member.value.elements()) {
            std::string subject;
            for (const char* key : {"root", "bra", "ket"})
                if (const JsonValue* value = entry.find(key))
                    subject += std::string(key) + " " + value->number_text() + " ";
            const auto name = name_of(member.key.substr(4), entry);
            require((member.key == "rdm_eigenvalue") == (entry.find("check") != nullptr),
                    "the entries of " + member.key);
            require(listed.emplace(subject + name, text_of(*entry.find("limit"))).second,
                    "a repeated entry of " + member.key);
        }
    require(listed == applied, "the entries of thresholds");
}

// The checks of the pair of roots 0 and 1, by name.
std::map<std::string, const JsonValue*> pair_records(const JsonValue& record) {
    std::map<std::string, const JsonValue*> result;
    for (const auto& item : record.find("transitions")->elements().at(0).find("checks")->elements())
        result[name_of(item.find("check")->string_value(), *item.find("block"))] = &item;
    require(result.size() == 3, "three records of a pair");
    return result;
}

// Two normalized columns of one label that are not orthogonal, RDM-EQ-003: the traces are
// the populations times the overlap 3/5.
template <mahoqc::RealScalar R> void overlapping_columns() {
    const Model<R> model({0, 1, 0, 0}, {3, 1}, 2);
    const DensityRequest request{1, {}, false, true};
    io::OutputOptions output;
    output.prefix = "overlap";
    output.directory = std::string("limits-") + std::string(mahoqc::scalar_traits<R>::name);
    auto report = model.report(request, output);
    auto result = model.result(0);
    const Index last = result.roots.vectors.rows() - 1;
    for (Index i = 0; i <= last; ++i) {
        result.roots.vectors(i, 0) = R(i == 0 ? 1 : 0);
        result.roots.vectors(i, 1) = R(i == 0 ? 3 : i == last ? 4 : 0) / R(5);
    }
    report.add_label(0, model.spaces[0], std::move(result));
    io::OutputParts parts;
    parts.thresholds = JsonValue::object();
    const auto record = report.finish(parts);
    const auto& pair = record.find("transitions")->elements().at(0);
    const auto near = [](const JsonValue& shown, const R& value, const std::string& what) {
        // A handful of sums and products of numbers below two.
        const R found = mahoqc::parse_decimal<R>(text_of(shown));
        require(mahoqc::math::abs(R(found - value)) <= R(16) * mahoqc::scalar_traits<R>::epsilon(),
                what + ": " + text_of(shown));
    };
    near(*pair.find("overlap"), R(3) / R(5), "the overlap");
    near(*pair.find("trace")->find("alpha"), R(9) / R(5), "the alpha trace");
    near(*pair.find("trace")->find("beta"), R(3) / R(5), "the beta trace");
    const auto records = pair_records(record);
    const auto limit =
        rdm::rounding_limit<R>(rdm::RoundingCheck::transition_trace, 1, 6, 4, {3, 1});
    for (const char* spin : {"alpha", "beta"}) {
        const JsonValue& item = *records.at(std::string("transition_trace spin ") + spin);
        near(*item.find("value"), R(0), std::string("the defect of ") + spin);
        require(item.find("status")->string_value() == (limit ? "passed" : "not_decisive") &&
                    item.find("limit")->is_null() == !limit,
                "the state of a transition trace");
        if (limit)
            require(text_of(*item.find("limit")) == text_of(io::scalar_value(*limit)),
                    "the limit of a transition trace");
    }
    require(parts.thresholds.find("rdm_transition_trace")->elements().size() == (limit ? 2 : 0),
            "the limits of the transition traces");
}

// No beta electron: its transition trace is an exact zero and not a rounding check.
template <mahoqc::RealScalar R> void transition_without_beta() {
    const Model<R> model({0, 1, 0, 0}, {2, 0}, 2);
    const DensityRequest request{1, {}, false, true};
    io::OutputOptions output;
    output.prefix = "empty";
    output.directory = std::string("limits-") + std::string(mahoqc::scalar_traits<R>::name);
    auto report = model.report(request, output);
    report.add_label(0, model.spaces[0], model.result(0));
    io::OutputParts parts;
    parts.thresholds = JsonValue::object();
    const auto record = report.finish(parts);
    const auto zero = [](const JsonValue& value) {
        return !value.is_null() && mahoqc::parse_decimal<R>(text_of(value)) == R(0);
    };
    const auto records = pair_records(record);
    const JsonValue& alpha = *records.at("transition_trace spin alpha");
    const JsonValue& beta = *records.at("transition_trace spin beta");
    require(zero(*record.find("transitions")->elements().at(0).find("trace")->find("beta")),
            "the trace of a spin without electrons");
    require(beta.find("status")->string_value() == "passed" && zero(*beta.find("value")) &&
                zero(*beta.find("limit")) && beta.find("reason")->is_null(),
            "the record of a spin without electrons");
    const bool decided =
        rdm::rounding_limit<R>(rdm::RoundingCheck::transition_trace, 1, 3, 4, {2, 0}).has_value();
    require(decided == !std::is_same_v<R, mahoqc::Binary32>, "binary32 decides no transition");
    require(alpha.find("status")->string_value() == (decided ? "passed" : "not_decisive"),
            "the record of the spin with electrons");
    const auto& applied = parts.thresholds.find("rdm_transition_trace")->elements();
    require(applied.size() == (decided ? 1 : 0), "the limits of a pair without beta electrons");
    if (decided)
        require(applied[0].find("spin")->string_value() == "alpha", "the spin of a limit");
    require(parts.warnings.size() == (decided ? 0 : 1), "the number of warnings");
    if (!decided)
        require(parts.warnings[0].find("size of this run: transition_trace. ") != std::string::npos,
                "the checks in the warning: " + parts.warnings[0]);
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2 || std::strcmp(argv[1], "unit") != 0)
        return mahoqc_ci_main(argc, argv);
    try {
        check_records<mahoqc::Binary32>();
        check_records<mahoqc::Binary64>();
        forbidden_elements<mahoqc::Binary32>();
        forbidden_elements<mahoqc::Binary64>();
        decisive_failures<mahoqc::Binary64>();
        limits_of_a_report<mahoqc::Binary32>();
        limits_of_a_report<mahoqc::Binary64>();
        overlapping_columns<mahoqc::Binary32>();
        overlapping_columns<mahoqc::Binary64>();
        transition_without_beta<mahoqc::Binary32>();
        transition_without_beta<mahoqc::Binary64>();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

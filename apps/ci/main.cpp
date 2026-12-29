// M7: a fresh restricted reference, then one spin-selected solve per blocking label.
#include "mahoqc/ci/density.hpp"
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/posthf/transform.hpp"
#include "mahoqc/rdm/conditions.hpp"
#include "mahoqc/rdm/derived.hpp"
#include "mahoqc/rdm/limits.hpp"

#include <array>
#include <string_view>

namespace {
constexpr std::string_view program_name = "mahoqc-ci";
constexpr std::array<std::string_view, 1> restart_programs{"mahoqc-scf"};
constexpr std::string_view restart_source_description = "mahoqc-scf";
} // namespace

#include "../common/scf_driver.hpp"

namespace {
namespace ci = mahoqc::ci;
constexpr Index mib = 1 << 20;
// clang-format off: each file uses the ones before it.
#include "plan.hpp"
#include "density_request.hpp"
#include "density_plan.hpp"
#include "input.hpp"
#include "report.hpp"
#include "../common/staged_files.hpp"
#include "density_report.hpp"
// clang-format on

// A selected label with its determinants.
struct LabelSpace {
    ci::CiSpace space;
    ci::SpaceCounts counts;
    Index roots;
};

template <mahoqc::RealScalar R>
JsonValue run_blocks(const ScfContext<R>& ctx, const Request<R>& request,
                     const ci::OrbitalPartition<R>& part, const ci::ActiveHamiltonian<R>& ham,
                     Budget budget) {
    const Index n = part.active.columns(), electrons = part.active_electrons;
    const Index na = (electrons + request.projection) / 2, nb = electrons - na;
    if (na > n || nb > n)
        throw_invalid_input("ci.roots", "No state at this projection");
    const auto orbit = part.active_orbitals();
    const auto strings = [&](Index e) {
        budget.strings(n, e, std::ssize(part.catalogue));
        ci::StringSpace result(orbit, e);
        budget.charge(std::ssize(result.groups()), sizeof(ci::StringGroup));
        return result;
    };
    const auto alpha = strings(na);
    std::optional<ci::StringSpace> separate;
    if (na != nb)
        separate.emplace(strings(nb));
    const ci::StringSpace& beta = separate ? *separate : alpha;
    auto blocks = JsonValue::array(), solvers = JsonValue::array();
    std::vector<JsonValue> roots;
    std::vector<ci::RestrictionRoot<R>> summaries;
    std::vector<ci::BlockCoverage<R>> coverage(part.catalogue.size());
    R cluster(0), spin_tolerance(0);
    const bool all = request.species == "all";
    const auto selected = [&](const auto& label) { return all || label.name == request.species; };
    const auto admit = [&](ci::LabelCode code) {
        ci::CiSpace space(alpha, beta, part.model, request.spin, code);
        const auto counts = ci::count_states(space, request.spin);
        if (!all && counts.spin_states < request.solver.roots)
            throw_invalid_input("ci.roots", "Too few states of the requested spin in this block");
        return LabelSpace{std::move(space), counts,
                          std::min(request.solver.roots, counts.spin_states)};
    };
    // With densities every size of the run is known and accepted before the first solve.
    std::vector<LabelSpace> planned;
    std::optional<DensityReport<R>> densities;
    if (request.density) {
        for (const auto& label : part.catalogue)
            if (selected(label))
                planned.push_back(admit(label.code));
        std::vector<PlannedLabel> labels;
        for (const auto& item : planned)
            labels.push_back({&item.space, item.roots, item.counts.spin_states});
        if (std::none_of(planned.begin(), planned.end(), [](const auto& p) { return p.roots; }))
            throw_invalid_input("ci.roots", "No states of the requested spin");
        const Index limit = request.memory * mib;
        densities.emplace(*request.density, part, ham, ctx.output,
                          plan_densities<R>(*request.density, orbit, {na, nb}, labels,
                                            request.solver, part.angular, limit - budget.remaining,
                                            limit),
                          limit);
    }
    std::size_t position = 0;
    for (const auto& label : part.catalogue) {
        if (!selected(label))
            continue;
        std::optional<LabelSpace> own;
        if (!densities)
            own.emplace(admit(label.code));
        const LabelSpace& current = own ? *own : planned[position];
        const ci::CiSpace& space = current.space;
        const auto& counts = current.counts;
        auto options = request.solver;
        options.roots = current.roots;
        const std::size_t number = position++;
        auto block = JsonValue::object();
        block.add("label", JsonValue::string(label.name));
        block.add("determinants", JsonValue::integer(counts.determinants));
        block.add("configurations", JsonValue::integer(counts.configurations));
        block.add("spin_states", JsonValue::integer(counts.spin_states));
        block.add("roots", JsonValue::integer(options.roots));
        block.add("alpha_strings", JsonValue::integer(alpha.size()));
        block.add("beta_strings", JsonValue::integer(beta.size()));
        blocks.append(std::move(block));
        if (!options.roots) {
            coverage[label.code].exhausted = true;
            continue;
        }
        auto solving = budget;
        if (densities)
            solving.charge(densities->plan().retained[number], 1);
        auto result = solve(space, ham, options, counts.spin_states, part.angular, solving);
        coverage[label.code] = result.coverage;
        cluster = std::max(cluster, result.cluster_tolerance);
        spin_tolerance = result.spin_tolerance;
        solvers.append(solver_record(label.name, result));
        for (Index k = 0; k < options.roots; ++k) {
            roots.push_back(root_record(space, part, result, k, ctx.result.total, request.leading));
            summaries.push_back({label.code, result.roots.values(k), result.roots.residuals(k)});
        }
        if (densities)
            densities->add_label(number, space, std::move(result));
    }
    if (roots.empty())
        throw_invalid_input("ci.roots", "No states of the requested spin");
    const auto* parent = ctx.spatial.enabled ? &ctx.spatial.working : nullptr;
    if (!part.angular) {
        const auto names = ci::restriction_labels<R>(part, parent, summaries, all, coverage);
        for (std::size_t j = 0; j < roots.size(); ++j)
            roots[j].add("full_group_label", names[j] ? JsonValue::string(*names[j]) : JsonValue());
    }
    auto& t = ctx.parts.thresholds;
    t.add("ci_spin_squared", io::scalar_value(spin_tolerance));
    t.add("ci_cluster", io::scalar_value(cluster));
    t.add("ci_angular", part.angular ? io::scalar_value(part.angular->tolerance) : JsonValue());
    t.add("ci_generator", part.angular ? io::scalar_value(part.angular->allowance) : JsonValue());
    t.add("ci_resolution", io::scalar_value(part.resolution));
    t.add("ci_gap", io::scalar_value(part.gap));
    t.add("ci_metric", io::scalar_value(part.metric));
    auto record = JsonValue::object();
    record.add("method", JsonValue::string(request.method));
    record.add("multiplicity", JsonValue::integer(request.spin + 1));
    record.add("twice_ms", JsonValue::integer(request.projection));
    record.add("space", space_record(part.model, request.spin,
                                     ctx.result.n_alpha - ctx.result.n_beta, ctx.method == "rohf"));
    record.add("blocking", blocking(part, parent ? parent->name : "C1"));
    record.add("orbitals", orbitals(part));
    record.add("core_energy", hartree(ham.core_energy));
    record.add("reference_energy", hartree(ctx.result.total));
    record.add("blocks", std::move(blocks));
    record.add("solver", std::move(solvers));
    record.add("angular_route", angular_record(part.angular));
    auto& array = record.add("roots", JsonValue::array());
    for (auto& item : roots)
        array.append(std::move(item));
    if (densities)
        record.add("density", densities->finish(ctx.parts));
    return record;
}

struct CiExtension {
    static constexpr std::initializer_list<std::string_view> sections{"ci"};
    static constexpr std::initializer_list<std::string_view> threshold_names{
        "overlap_eigenvalue", "energy_change", "orbital_gradient",
        "symmetry_distance",  "ci_residual",   "ci_energy_change"};

    void check_method(std::string_view name) const {
        if (name == "uhf")
            throw Error(ErrorKind::unsupported, "CI requires RHF or ROHF", "method.name");
    }
    template <mahoqc::RealScalar R>
    Request<R> before_scf(const io::Input<R>& input, const mahoqc::scf::ScfOptions<R>&,
                          io::OutputParts& parts,
                          const mahoqc::system::Molecule<R>& molecule) const {
        return controls(input, parts, molecule.electron_counts());
    }
    template <mahoqc::RealScalar R>
    std::function<void(JsonValue&)> operator()(const ScfContext<R>& ctx, Request<R> request) const {
        const Spatial<R>& sp = ctx.spatial;
        std::optional<ci::ReferenceSymmetry<R>> sym;
        if (sp.enabled)
            sym.emplace(ci::ReferenceSymmetry<R>{sp.working, sp.adapted, ctx.basis, *sp.overlap});
        const ci::OrbitalPartition<R> part = ci::partition_orbitals(
            ctx.problem, ctx.options, ctx.result, request.selection, sym ? &*sym : nullptr);
        if (request.species.empty()) {
            ci::LabelCode reference = 0;
            for (const auto& level : part.levels)
                if (level.occupation == ci::OrbitalClass::open)
                    for (auto code : level.labels)
                        reference ^= code;
            request.species = part.model == ci::Model::cis ? "all" : label_name(part, reference);
            ctx.parts.input = with_member(ctx.parts.input, "ci",
                                          with_member(member(ctx.parts.input, "ci"), "species",
                                                      JsonValue::string(request.species)));
        }
        if (request.species != "all" &&
            std::none_of(part.catalogue.begin(), part.catalogue.end(),
                         [&](const auto& label) { return label.name == request.species; }))
            throw_invalid_input("ci.species", "Unknown blocking label");
        const Index n = part.active.columns(), square = product(n, n);
        Budget budget{request.memory * mib};
        budget.charge(product(square, square), slot_bytes<R>());
        const auto dense = [&] {
            const auto transformed =
                mahoqc::posthf::transform_active<R>(ctx.problem, part.active, request.memory);
            auto expanding = budget;
            expanding.charge(transformed.unique.size(), slot_bytes<R>());
            return ci::DenseTwoElectron<R>(n, transformed.unique.view());
        }();
        budget.charge(square, slot_bytes<R>());
        const auto ham =
            ci::inactive_fock<R>(ctx.problem, part.inactive, part.active, dense, sp.enabled);
        auto record = run_blocks(ctx, request, part, ham, budget);
        JsonValue files;
        if (request.write) {
            files = write_side_car([&] {
                auto out = JsonValue::object();
                out.add("one_body",
                        io::side_car_array<R>(
                            {ham.one_body.data(), static_cast<std::size_t>(square)},
                            std::array<Index, 2>{n, n}, "hartree", "ci_one_body", ctx.output));
                out.add("two_body",
                        io::side_car_array<R>(dense.values(), std::array<Index, 4>{n, n, n, n},
                                              "hartree", "ci_two_body", ctx.output));
                return out;
            });
        }
        return [record = std::move(record), files = std::move(files)](JsonValue& results) mutable {
            results.add("ci", std::move(record));
            if (!files.is_null())
                results.add("ci_integrals", std::move(files));
        };
    }
};
} // namespace

int main(int argc, char** argv) { return scf_driver_main(argc, argv, CiExtension{}); }

// mahoqc-gausslet-mp2: closed-shell second-order energy in the product basis of gausslets for the
// determinant of an output document of mahoqc-gausslet-scf. See docs/design/gausslet-mp2.md.
//
// Usage: mahoqc-gausslet-mp2 <input.json>
//        mahoqc-gausslet-mp2 -
//        mahoqc-gausslet-mp2 --version
#include "../common/gausslet_program.hpp"
#include "../common/gausslet_reference.hpp"
#include "input.hpp"
#include "report.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/gausslet_mp2/active_space.hpp"
#include "mahoqc/gausslet_mp2/remainder.hpp"
#include "mahoqc/gausslet_product/hamiltonian.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

using namespace mahoqc;
using namespace mahoqc::app::gausslet_mp2_program;
using app::gausslet_program::PreparationType;

constexpr app::gausslet_program::Program program{"mahoqc-gausslet-mp2", {}, {"gausslet_mp2"}};

void refuse_sections(const io::JsonValue& document) {
    for (const std::string_view unused : {"method", "basis", "symmetry"})
        if (document.find(unused) != nullptr)
            io::throw_invalid_input(std::string(unused),
                                    "mahoqc-gausslet-mp2 takes the determinant and its basis from "
                                    "gausslet_mp2.reference and does not use the section " +
                                        std::string(unused) + "; remove it from the input");
}

// The modules know no keys, so a refusal of theirs that belongs to one gets it here.
template <class Action>
std::invoke_result_t<const Action&> at_key(std::string_view key, const Action& action) {
    try {
        return action();
    } catch (const Error& error) {
        if (!error.location().empty() || error.kind() == ErrorKind::numerical_failure)
            throw;
        throw Error(error.kind(), error.what(), std::string(key));
    }
}

// docs/design/gausslet-mp2.md, "Clarified in implementation (part C)". The numbers of orbitals that
// a cut keeps are not known yet, so the largest possible ones are taken. Refused here, before any
// application of an operator.
template <RealScalar Real, RealScalar Work>
Index planned_bytes(const gausslet_product::ProductPlan<Real, Work>& plan,
                    const Request<Real>& request) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    std::optional<Index> planned;
    try {
        const gausslet_product::ProductSizes& sizes = plan.sizes();
        const Index factors = sum(sizes.factor_bytes, sum(sizes.pair_bytes, sizes.grouped_bytes));
        const Index orbitals = product({sizes.functions, request.occupied, stored_bytes<Real>()});
        const Index kept = std::min(request.space, request.functions);
        const bool cut = kept < request.functions;
        const auto space = [&](Index functions, std::optional<Index> first,
                               std::optional<Index> second) -> Index {
            return gausslet_mp2::space_sizes(plan, request.occupied, request.frozen, functions,
                                             first, second)
                .total;
        };
        std::optional<Index> active;
        if (request.active)
            active = std::min(kept, request.active->orbitals.value_or(kept));
        const Index held = space(kept, std::nullopt, active);
        Index most = held;
        if (cut)
            most = std::max(most, space(request.functions, kept, std::nullopt));
        if (request.step.vectors > 0)
            most = std::max(most,
                            sum(held, gausslet_mp2::step_sizes(plan, request.occupied,
                                                               request.frozen, kept, request.step)
                                          .total));
        if (request.active && request.active->integrals)
            most = std::max(
                most, sum(held, gausslet_mp2::active_sizes(plan, request.occupied, *active).total));
        planned = sum(sum(factors, orbitals), most);
    } catch (const Error& error) {
        if (std::string_view(error.what()).find("not representable") == std::string_view::npos)
            throw;
    }
    if (!planned.has_value() || *planned > request.bytes)
        io::throw_invalid_input(
            std::string(memory_key),
            "The calculation needs " +
                (planned.has_value() ? std::to_string(*planned) : std::string("more than 2^63")) +
                " bytes by its plan, above the limit of " + std::to_string(request.bytes) +
                " bytes");
    return *planned;
}

// The order of docs/design/gausslet-mp2.md: keys, files, molecule and memory before the first
// application of an operator; files get their names last.
template <RealScalar Real>
io::JsonValue calculate(const io::InputDocument& document, io::OutputParts& parts) {
    using Work = PreparationType<Real>;
    const io::Input<Real> input =
        io::read_input<Real>(document.json, document.source, program.thresholds, program.sections);
    parts.input = input.echo;
    refuse_sections(input.echo);
    const system::Molecule<Real> molecule = system::make_molecule(input.system);
    const Request<Real> request = read_request(input, molecule, parts);

    const std::string key(reference_key);
    app::GaussletReference<Real, Work> given = app::read_reference<Real, Work>(
        document.source.directory / request.reference, key, molecule, parts.data_files);
    const Real repulsion = given.hamiltonian.system.repulsion;
    const gausslet_product::ProductFactors<Real, Work> factors =
        gausslet_product::rebuild_factors(given.hamiltonian);
    given.hamiltonian = {};
    const Index planned =
        at_key(functions_key, [&]() -> Index { return planned_bytes(factors.plan(), request); });
    // The module refuses this number too, but only after the determinant and the sampling.
    if (!(gausslet_mp2::detail::dependence_limit<Real>(request.functions) < 1))
        throw Error(ErrorKind::unsupported, "Too many virtual functions for the scalar type",
                    std::string(functions_key));
    const io::OutputOptions& output = input.settings.output;
    if (request.active)
        app::gausslet_program::check_output(output);
    else
        io::check_output_directory(output);

    // The determinant.
    const Real limit = app::check_reference(given, factors, key);
    parts.thresholds.add("reference_residual", io::real_value(limit));
    const gausslet_mp2::Reference<Real, Work> reference(
        factors, std::as_const(given.orbitals).view(), request.frozen, limit);

    // The space, its first cut and the energy in it.
    gausslet_mp2::GivenSpace<Real, Work> all =
        at_key(functions_key, [&]() -> gausslet_mp2::GivenSpace<Real, Work> {
            return gausslet_mp2::virtual_space(
                reference, gausslet_mp2::sampled_functions(factors, request.shells));
        });
    gausslet_mp2::VirtualSpace<Real, Work> space = std::move(all.space);
    gausslet_mp2::SpaceEnergy<Real> energy = gausslet_mp2::space_energy(reference, space);
    gausslet_mp2::NaturalOrbitals<Real> natural = gausslet_mp2::natural_orbitals(energy);
    Counts counts{request.functions, all.left_out, space.size(), space.size()};
    io::JsonValue occupations = space_record(counts, natural.occupations);
    if (request.space < space.size()) {
        space = at_key(space_key, [&]() -> gausslet_mp2::VirtualSpace<Real, Work> {
            return gausslet_mp2::natural_space(reference, space, natural, request.space);
        });
        energy = gausslet_mp2::space_energy(reference, space);
        counts.kept = space.size();
        occupations = space_record(counts, natural.occupations);
        natural = gausslet_mp2::natural_orbitals(energy);
    }
    parts.thresholds.add("level_gap", io::real_value(space.gap));

    // The second cut, before the long step, so that a refusal comes early.
    std::optional<ActiveSpace<Real, Work>> active;
    if (request.active) {
        const ActiveRequest<Real>& asked = *request.active;
        active = at_key(asked.key(), [&]() -> ActiveSpace<Real, Work> {
            const Index count = asked.orbitals.has_value()
                                    ? *asked.orbitals
                                    : gausslet_mp2::count_by_occupation(natural, *asked.occupation);
            ActiveSpace<Real, Work> result{
                gausslet_mp2::natural_space(reference, space, natural, count),
                std::move(natural.occupations), Real(0)};
            result.correlation = gausslet_mp2::space_energy(reference, result.space).correlation;
            return result;
        });
    }

    // One step in the whole empty space. Its samples end with this block, before the integrals of
    // the active space need their memory: planned_bytes() counts one or the other.
    io::JsonValue results = io::JsonValue::object();
    bool stepped = false, judged = false;
    {
        NoStep why = NoStep::none;
        std::optional<gausslet_mp2::StepEnergy<Real>> step;
        if (space.size() == reference.functions() - reference.occupied())
            why = NoStep::whole_space;
        else if (request.step.vectors == 0)
            why = NoStep::not_requested;
        else
            step = gausslet_mp2::step_energy(reference, space, energy, request.step);
        if (step && !step->first) {
            why = NoStep::vanishes;
            step.reset();
        }
        const gausslet_mp2::StepEnergy<Real>* one = step ? &*step : nullptr;
        stepped = one != nullptr;
        judged = why == NoStep::whole_space || (stepped && one->second);
        if (stepped)
            warn_of_step(*one, parts.warnings);
        results.add("energy", energy_record(given.energy, energy, one, why));
        results.add("opposite_spin", hartree(stepped ? one->opposite_spin : energy.opposite_spin));
        results.add("same_spin", hartree(stepped ? one->same_spin : energy.same_spin));
        results.add("pairs", pair_records(energy, one));
        results.add("space", std::move(occupations));
        results.add("step", stepped ? step_record(*one, request) : io::JsonValue());
    }

    // Files under temporary names, then the whole document, then the final names.
    std::vector<io::StagedSideCar> files;
    results.add("active_space", active ? app::gausslet_program::with_output([&]() -> io::JsonValue {
                    return active_record(reference, *active, request.active->integrals, repulsion,
                                         output, files);
                })
                                       : io::JsonValue());
    results.add("not_estimated", not_estimated(judged));
    results.add("statement", io::JsonValue::string(stepped ? one_step_statement : space_statement));
    io::JsonValue& memory = results.add("memory", io::JsonValue::object());
    memory.add("planned_bytes", io::JsonValue::integer(planned));
    memory.add("limit_bytes", io::JsonValue::integer(request.bytes));
    app::gausslet_program::with_output([&] {
        for (io::StagedSideCar& file : files)
            file.publish();
    });
    return results;
}

} // namespace

int main(int argc, char** argv) {
    return app::gausslet_program::run_program(
        argc, argv, program,
        []<RealScalar Real>(const io::InputDocument& document, io::OutputParts& parts)
            -> io::JsonValue { return calculate<Real>(document, parts); });
}

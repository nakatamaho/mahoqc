// mahoqc-gausslet-cc: closed-shell CCSD and CCSD(T) in the product basis of gausslets, for an
// active space of an output document of mahoqc-gausslet-mp2 with the energy outside of it. See
// docs/design/gausslet-cc.md.
//
// Usage: mahoqc-gausslet-cc <input.json>
//        mahoqc-gausslet-cc -
//        mahoqc-gausslet-cc --version
#include "input.hpp"
#include "report.hpp"
#include "space.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/gausslet_cc/outside.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace {

using namespace mahoqc;
using namespace mahoqc::app::gausslet_cc_program;
using app::gausslet_program::PreparationType;

constexpr app::gausslet_program::Program program{"mahoqc-gausslet-cc", {}, {"gausslet_cc"}};

void refuse_sections(const io::JsonValue& document) {
    for (const std::string_view unused : {"method", "basis", "symmetry"})
        if (document.find(unused) != nullptr)
            io::throw_invalid_input(std::string(unused),
                                    "mahoqc-gausslet-cc takes the determinant and its basis from "
                                    "the run that gausslet_cc.space names and does not use the "
                                    "section " +
                                        std::string(unused) + "; remove it from the input");
}

// The modules know no keys. What fails because the files do not belong together gets the key that
// names them.
template <class Action> std::invoke_result_t<const Action&> of_space(const Action& action) {
    try {
        return action();
    } catch (const Error& error) {
        if (!error.location().empty())
            throw;
        throw Error(error.kind(), error.what(), std::string(space_key));
    }
}

struct PlannedBytes {
    Index total;
    Index active; // the limit for `solve_active`: its own arrays and those of `cc`
};

// Bytes of `cc` for a closed shell of n functions, the larger of CCSD and the triples, by the
// schedule of docs/design/cc.md, "Memory". `cc` gets no more than this, so that another plan of its
// own would be refused there and not exceed the limit of the input.
template <RealScalar Real> Index coupled_plan(Index o, Index v, Index diis_size, bool triples) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    const auto times = [](Index a, auto... more) -> Index { return product({a, Index(more)...}); };
    const Index n = sum(o, v), x = times(o, v), xx = times(x, x), pairs = times(o, o + 1) / 2;
    const Index arrays = sum(sum(times(2, x), times(8, xx)),
                             sum(sum(times(o, o, o, v), times(o, o, o, o)), times(10, n, n)));
    const Index history = diis_size < 2 ? 0 : times(diis_size, sum(times(2, x), times(x, x + 1)));
    const Index phase =
        std::max({times(2, n, n, n), times(2, std::min(Index(32), pairs), n, n), times(3, x, x)});
    Index most = sum(sum(arrays, history), phase);
    if (triples && o >= 2 && v >= 2)
        most =
            std::max(most, sum(sum(sum(x, times(2, xx)), sum(times(o, o, o, v), times(6, v, v, v))),
                               sum(times(2, n, n, n), times(10, n, n))));
    return times(most, stored_bytes<Real>());
}

// docs/design/gausslet-cc.md, "Clarified in implementation (part B)". Refused here, before any
// application of an operator.
template <RealScalar Real, RealScalar Work>
PlannedBytes planned_bytes(const gausslet_product::ProductPlan<Real, Work>& plan,
                           const Request<Real>& request, Index active, bool outside) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    std::optional<PlannedBytes> planned;
    try {
        const gausslet_product::ProductSizes& sizes = plan.sizes();
        const Index factors = sum(sizes.factor_bytes, sum(sizes.pair_bytes, sizes.grouped_bytes));
        const Index orbitals = product({sizes.functions, request.occupied, stored_bytes<Real>()});
        const Index space =
            gausslet_mp2::space_sizes(plan, request.occupied, 0, active, std::nullopt, std::nullopt)
                .total;
        const gausslet_cc::ActiveBytes own =
            gausslet_cc::active_bytes<Real>(request.occupied, active);
        const Index solution =
            sum(own.total, coupled_plan<Real>(request.occupied, active, request.solver.diis_size,
                                              request.triples));
        Index most = solution;
        if (outside) // beside the amplitudes and B^ij
            most = std::max(
                most, sum(own.matrices, gausslet_cc::coupled_bytes(plan, request.occupied, active,
                                                                   request.ratio.vectors)
                                            .total));
        planned = {sum(sum(factors, orbitals), sum(space, most)), solution};
    } catch (const Error& error) {
        if (std::string_view(error.what()).find("not representable") == std::string_view::npos)
            throw;
    }
    if (!planned.has_value() || planned->total > request.bytes)
        io::throw_invalid_input(std::string(memory_key),
                                "The calculation needs " +
                                    (planned.has_value() ? std::to_string(planned->total)
                                                         : std::string("more than 2^63")) +
                                    " bytes by its plan, above the limit of " +
                                    std::to_string(request.bytes) + " bytes");
    return *planned;
}

// The second-order energy of the active space formed anew against the recorded one, within the
// count of the roundings of an energy in G3 for one hartree and the energy itself.
template <RealScalar Real, RealScalar Work>
Real second_order(const gausslet_mp2::Reference<Real, Work>& reference,
                  const gausslet_mp2::VirtualSpace<Real, Work>& space, const Real& recorded) {
    const Real energy = gausslet_mp2::space_energy(reference, space).correlation;
    const Index roundings = gausslet_scf::detail::energy_roundings(
        gausslet_scf::detail::action_roundings(reference.factors().plan()), reference.functions(),
        reference.occupied());
    const Real limit = math::convert<Real>(math::from_integer<Work>(roundings)) *
                       scalar_traits<Real>::epsilon() * Real(1 + math::abs(energy));
    if (!(math::abs(Real(energy - recorded)) <= limit))
        throw Error(ErrorKind::numerical_failure,
                    "The second-order energy of the active space is not the recorded one",
                    std::string(space_key));
    return energy;
}

// The order of docs/design/gausslet-cc.md: keys, files, molecule and memory before the first
// application of an operator.
template <RealScalar Real>
io::JsonValue calculate(const io::InputDocument& document, io::OutputParts& parts) {
    using Work = PreparationType<Real>;
    const io::Input<Real> input =
        io::read_input<Real>(document.json, document.source, program.thresholds, program.sections);
    parts.input = input.echo;
    refuse_sections(input.echo);
    const system::Molecule<Real> molecule = system::make_molecule(input.system);
    Request<Real> request = read_request(input, molecule, parts);

    const std::string key(space_key);
    GivenSpace<Real, Work> given =
        read_space<Real, Work>(document.source.directory / request.space, key, request.occupied,
                               molecule, parts.data_files);
    const gausslet_product::ProductFactors<Real, Work> factors =
        gausslet_product::rebuild_factors(given.reference.hamiltonian);
    given.reference.hamiltonian = {};
    const Index functions = given.orbitals.rows(), active = given.orbitals.columns();
    const bool vectors = request.ratio.vectors > 0;
    const PlannedBytes planned =
        planned_bytes(factors.plan(), request, active,
                      vectors && given.whole && active != functions - request.occupied);
    io::check_output_directory(input.settings.output);

    // The determinant, its canonical orbitals and the space as they are in the files.
    const Real limit = app::check_reference(given.reference, factors, key);
    parts.thresholds.add("reference_residual", io::real_value(limit));
    const auto reference = of_space([&]() -> gausslet_mp2::Reference<Real, Work> {
        return {factors, std::as_const(given.reference.orbitals).view(), 0, limit,
                std::as_const(given.rotation).view()};
    });
    const gausslet_mp2::VirtualSpace<Real, Work> space =
        of_space([&]() -> gausslet_mp2::VirtualSpace<Real, Work> {
            auto result = gausslet_cc::given_space(reference, std::move(given.orbitals));
            gausslet_cc::check_integrals(reference, result, given.integrals);
            return result;
        });
    const Real second = second_order(reference, space, given.correlation);
    request.solver.residual = cc::default_residual<Real>(request.occupied + active);
    request.solver.memory_limit = planned.active;
    parts.thresholds.add("level_gap", io::real_value(space.gap));
    parts.thresholds.add("cc_residual", io::real_value(request.solver.residual));
    parts.thresholds.add("cc_energy_change", io::real_value(request.solver.energy_change));

    const gausslet_cc::ActiveSolution<Real> solution =
        gausslet_cc::solve_active(reference, space, std::move(given.integrals),
                                  given.reference.energy, {request.triples, request.solver});
    const gausslet_cc::CoupledEnergy<Real> energy =
        gausslet_cc::coupled_energy(reference, space, solution, given.whole, request.ratio);
    const bool computed = energy.outside == Outside::computed;
    warn(energy, parts.warnings);

    io::JsonValue results = io::JsonValue::object();
    results.add("energy", energy_record(given.reference.energy, energy, vectors));
    results.add("standard_deviation", computed ? hartree(energy.deviation) : io::JsonValue());
    results.add("left", computed ? hartree(energy.left) : io::JsonValue());
    results.add("ratio", computed ? ratio_record(*energy.ratio, request.ratio) : io::JsonValue());
    results.add("second_order", second_order_record(given, second));
    results.add("active_space",
                active_record(solution.ccsd.energy, functions, request.occupied, active));
    results.add("singles", computed ? singles_record(*energy.outer) : io::JsonValue());
    results.add("triples", solution.triples
                               ? triples_record(*solution.triples,
                                                Real(given.reference.energy + energy.correlation))
                               : io::JsonValue());
    results.add("solver", solver_record(solution.ccsd));
    results.add("t1_diagnostic", io::real_value(solution.t1_diagnostic));
    results.add("not_estimated", not_estimated(energy.outside, given.left.has_value(),
                                               request.triples && request.occupied > 1));
    results.add("statement", io::JsonValue::string(statement(energy.outside)));
    io::JsonValue& memory = results.add("memory", io::JsonValue::object());
    memory.add("planned_bytes", io::JsonValue::integer(planned.total));
    memory.add("limit_bytes", io::JsonValue::integer(request.bytes));
    return results;
}

} // namespace

int main(int argc, char** argv) {
    return app::gausslet_program::run_program(
        argc, argv, program,
        []<RealScalar Real>(const io::InputDocument& document, io::OutputParts& parts)
            -> io::JsonValue { return calculate<Real>(document, parts); });
}

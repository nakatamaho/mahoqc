// mahoqc-gausslet-scf: closed-shell Hartree-Fock in the product basis of gausslets, and the export
// of its Hamiltonian. See docs/design/gausslet-executable.md.
//
// Usage: mahoqc-gausslet-scf <input.json>
//        mahoqc-gausslet-scf -
//        mahoqc-gausslet-scf --version
#include "../common/gausslet_data.hpp"
#include "../common/gausslet_line.hpp"
#include "../common/gausslet_program.hpp"
#include "input.hpp"
#include "report.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/gausslet_product/hamiltonian.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>

namespace {

using namespace mahoqc;
using namespace mahoqc::app::gausslet_program;

constexpr Program program{"mahoqc-gausslet-scf", threshold_names, {"gausslet"}};

// The modules know no keys, so a refusal of theirs gets the one that it belongs to. The first text
// that fits decides; the tests of the program fix each of them.
template <class Action> std::invoke_result_t<const Action&> with_keys(const Action& action) {
    constexpr std::pair<std::string_view, const char*> keys[]{
        {"Core size", "gausslet.core_factor"},
        {"cannot all be put on sites", "gausslet.on_sites"},
        {"Alignment", "gausslet.on_sites"},
        {"Tolerance of the sum", "gausslet.coulomb_sum.tolerance"},
        {"Range of the Gaussian sum", "gausslet.coulomb_sum.range"},
        {"of the sum", "gausslet.coulomb_sum"},
        {"Sum without", "gausslet.coulomb_sum"},
        {"Sum outside", "gausslet.coulomb_sum"},
        {"Size of the product basis", "gausslet.box"},
        {"Site range", "gausslet.box"},
        {"More occupied orbitals than functions", "gausslet.box"},
        {"independent starting vectors", "gausslet.start"}};
    try {
        return action();
    } catch (const Error& error) {
        const std::string_view text = error.what();
        for (const auto& [part, key] : keys)
            if (error.location().empty() && text.find(part) != std::string_view::npos)
                throw Error(error.kind(), error.what(), key);
        throw;
    }
}

template <RealScalar Work>
void check_sites(const std::array<gausslet_product::SiteLabels, 3>& sites,
                 const gausslet::Line<Work>& line) {
    for (std::size_t i = 0; i < 3; ++i) {
        const auto [first, last] = sites[i];
        if (first < -line.domain.sites || last > line.domain.sites)
            throw Error(ErrorKind::unsupported,
                        "Sites " + std::to_string(first) + " to " + std::to_string(last) +
                            " of axis " + std::string(axis_names[i]) +
                            " leave the range of the line, " + std::to_string(line.domain.sites) +
                            " sites on each side",
                        "gausslet.box");
    }
}

// docs/design/gausslet-executable.md, "Memory". Refused here, before any integral.
template <RealScalar Real, RealScalar Work>
Index planned_bytes(const gausslet_product::ProductPlan<Real, Work>& plan,
                    const gausslet::Line<Work>& line, const system::Molecule<Real>& molecule,
                    const Request<Real>& request) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    const gausslet_product::ProductSizes& sizes = plan.sizes();
    if (request.dense && sizes.dense_bytes > request.dense_bytes)
        io::throw_invalid_input("gausslet.export.dense_mib",
                                "One dense matrix needs " + std::to_string(sizes.dense_bytes) +
                                    " bytes, above the limit of " +
                                    std::to_string(request.dense_bytes) + " bytes");
    std::optional<Index> planned;
    try {
        const Index factors = sum(sizes.factor_bytes, sum(sizes.pair_bytes, sizes.grouped_bytes));
        const gausslet_scf::ClosedShellSizes solver =
            gausslet_scf::closed_shell_sizes(plan, &line, molecule, request.solver);
        planned = sum(factors, solver.total);
        if (request.hamiltonian) {
            const Index orbitals =
                product({sizes.functions, solver.occupied, stored_bytes<Real>()});
            const Index dense = request.dense ? product({3, sizes.dense_bytes}) : 0;
            planned = std::max(*planned, sum(sum(product({3, factors}), orbitals), dense));
        }
    } catch (const Error& error) {
        if (std::string_view(error.what()).find("not representable") == std::string_view::npos)
            throw;
        planned.reset();
    }
    if (!planned.has_value() || *planned > request.solver.bytes)
        io::throw_invalid_input(
            "gausslet.memory_mib",
            "The calculation needs " +
                (planned.has_value() ? std::to_string(*planned) : std::string("more than 2^63")) +
                " bytes by its plan, above the limit of " + std::to_string(request.solver.bytes) +
                " bytes");
    return *planned;
}

io::JsonValue line_file(const std::string& name, const std::string& file,
                        const std::string& sha256) {
    io::JsonValue entry = io::JsonValue::object();
    entry.add("kind", io::JsonValue::string("gausslet_line"));
    entry.add("name", io::JsonValue::string(name));
    entry.add("file", io::JsonValue::string(file));
    entry.add("sha256", io::JsonValue::string(sha256));
    io::JsonValue files = io::JsonValue::array();
    files.append(std::move(entry));
    return files;
}

// The order of docs/design/gausslet-executable.md, "Order of a run". The parts of the output are
// filled in as they become known, so that an error document keeps them.
template <RealScalar Real>
io::JsonValue calculate(const io::InputDocument& document, io::OutputParts& parts) {
    using Work = PreparationType<Real>;
    const io::Input<Real> input =
        io::read_input<Real>(document.json, document.source, program.thresholds, program.sections);
    parts.input = input.echo;
    io::JsonValue method;
    const Index updates = read_method(input.echo, method);
    const system::Molecule<Real> molecule = system::make_molecule(input.system);
    const Request<Real> request = read_request(input, updates, method, molecule, parts);

    const app::GaussletLine<Work> line = app::gausslet_line<Work>(request.line);
    parts.data_files = line_file(line.name, line.file, line.sha256);
    // Given sites before the plan, which would refuse some of them for a consequence.
    using Sites = std::array<gausslet_product::SiteLabels, 3>;
    if (std::holds_alternative<Sites>(request.product.box))
        check_sites(std::get<Sites>(request.product.box), line.line);
    const gausslet_product::ProductPlan<Real, Work> plan =
        with_keys([&]() -> gausslet_product::ProductPlan<Real, Work> {
            return gausslet_product::plan<Work>(molecule, request.product);
        });
    const std::array<gausslet_product::AxisPlan<Real, Work>, 3>& axes = plan.axes();
    check_sites({axes[0].sites, axes[1].sites, axes[2].sites}, line.line);
    const Index planned =
        with_keys([&]() -> Index { return planned_bytes(plan, line.line, molecule, request); });
    const io::OutputOptions& output = input.settings.output;
    check_output(output);
    warn_of_plan(molecule, plan, parts.warnings);

    const gausslet_product::ProductFactors<Real, Work> factors =
        gausslet_product::add_interaction(gausslet_product::prepare_one_body(plan, line.line));
    const gausslet_scf::ClosedShell<Real, Work> solved =
        with_keys([&]() -> gausslet_scf::ClosedShell<Real, Work> {
            return gausslet_scf::solve_closed_shell(factors, molecule, request.solver);
        });
    if (solved.outcome != gausslet_scf::Outcome::converged)
        refuse_unconverged(solved, request.solver.residual);
    const gausslet_scf::ClosedShellSolution<Real, Work>& solution = *solved.solution;

    // Files under temporary names, then the whole document, then the final names.
    app::HamiltonianDocument hamiltonian;
    if (request.hamiltonian) {
        const std::optional<Index> dense =
            request.dense ? std::optional<Index>(request.dense_bytes) : std::nullopt;
        const auto data = gausslet_product::export_hamiltonian(
            molecule, factors, gausslet_product::ExportRequest<Real>{line.bank, "", dense});
        hamiltonian = with_output(
            [&]() -> app::HamiltonianDocument { return app::write_hamiltonian(data, output); });
    }
    io::StagedSideCar orbitals = with_output(
        [&]() -> io::StagedSideCar { return app::stage_orbitals(solution.orbitals, output); });

    io::JsonValue results = io::JsonValue::object();
    results.add("energy", energy_record(solution.energy));
    io::JsonValue& electrons = results.add("electron_counts", io::JsonValue::object());
    electrons.add("n_alpha", io::JsonValue::integer(molecule.electron_counts().alpha));
    electrons.add("n_beta", io::JsonValue::integer(molecule.electron_counts().beta));
    results.add("orbitals", orbital_record(solution.epsilon, orbitals.description()));
    results.add("solver", solver_record(solved));
    results.add("error_estimates", error_record(solution, *solved.history.back().noise));
    results.add("basis", basis_record(plan, line));
    results.add("hamiltonian", std::move(hamiltonian.value));
    io::JsonValue& memory = results.add("memory", io::JsonValue::object());
    memory.add("planned_bytes", io::JsonValue::integer(planned));
    memory.add("limit_bytes", io::JsonValue::integer(request.solver.bytes));
    warn_of_solution(solved.history.back(), parts.warnings);

    with_output([&] {
        for (io::StagedSideCar& file : hamiltonian.files)
            file.publish();
        orbitals.publish();
    });
    return results;
}

} // namespace

int main(int argc, char** argv) {
    return run_program(argc, argv, program,
                       []<RealScalar Real>(const io::InputDocument& document,
                                           io::OutputParts& parts) -> io::JsonValue {
                           return calculate<Real>(document, parts);
                       });
}

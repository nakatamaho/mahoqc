// mahoqc-gausslet-scf: closed-shell Hartree-Fock in the product basis of gausslets, and the export
// of its Hamiltonian. See docs/design/gausslet-executable.md.
//
// Usage: mahoqc-gausslet-scf <input.json>
//        mahoqc-gausslet-scf -
//        mahoqc-gausslet-scf --version
#include "../common/gausslet_data.hpp"
#include "../common/gausslet_line.hpp"
#include "../common/version.hpp"
#include "input.hpp"
#include "report.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/gausslet_product/hamiltonian.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/system/molecule.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <exception>
#include <iostream>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>

namespace {

using namespace mahoqc;
using namespace mahoqc::app::gausslet_program;

constexpr std::string_view program_name = "mahoqc-gausslet-scf";
constexpr int success_exit_status = 0;
constexpr int failure_exit_status = 1;

// The thread count of the BLAS and LAPACK library, or no value when it cannot be determined.
std::optional<std::int64_t> backend_threads() {
    try {
        return linalg::backend_threads();
    } catch (const Error&) {
        return std::nullopt;
    }
}

// The errors are those of mahoqc-system (docs/design/system.md).
void set_threads(Index count) {
    try {
        linalg::set_backend_threads(count);
    } catch (const Error& error) {
        const bool rejected =
            error.kind() == ErrorKind::invalid_input ||
            (error.kind() == ErrorKind::unsupported && backend_threads().has_value());
        if (!rejected)
            throw;
        throw Error(ErrorKind::invalid_input, error.what(), "numerics.threads");
    }
}

io::LinearAlgebraBackEnd back_end() {
    return {.description = linalg::backend_description(), .threads = backend_threads()};
}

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

void check_output(const io::OutputOptions& output) {
    io::check_output_directory(output);
    if (output.prefix.empty())
        io::throw_invalid_input("output.prefix",
                                "A side-car file is written, so output.prefix must be given when "
                                "the input arrives on standard input");
}

// An I/O error is one of the output directory.
template <class Action> std::invoke_result_t<const Action&> with_output(const Action& action) {
    try {
        return action();
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::io_failure)
            throw;
        throw Error(error.kind(), error.what(), "output.directory");
    }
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
    // The preparation type of the integrals.
    using Work = std::conditional_t<scalar_traits<Real>::name == "binary32", Binary64, Real>;
    parts.provenance =
        io::provenance_record(program_name, io::scalar_type_record<Real>(), back_end());
    const io::Input<Real> input =
        io::read_input<Real>(document.json, document.source, threshold_names, {"gausslet"});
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

io::JsonValue run(std::string_view argument, io::OutputParts& parts) {
    const io::InputDocument document = io::load_input_document(argument);
    const io::RunSettings settings =
        io::read_run_settings(document.json, document.source, threshold_names, {"gausslet"});
    // Before any value of a scalar type exists (docs/design/runtime-model.md).
    set_threads(settings.numerics.threads);
    establish_numerical_context(settings.numerics.numerical_context());
    const std::string& type = settings.numerics.scalar_type;
    if (type == "binary32")
        return calculate<Binary32>(document, parts);
    if (type == "binary64")
        return calculate<Binary64>(document, parts);
#if defined(MAHOQC_ENABLE_BINARY128)
    if (type == "binary128")
        return calculate<Binary128>(document, parts);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (type == "mpfr")
        return calculate<MultiPrecision>(document, parts);
#endif
    // read_run_settings accepts only the scalar types of this build.
    throw Error(ErrorKind::internal_error, "No instantiation for the scalar type " + type);
}

} // namespace

int main(int argc, char** argv) {
    if (const std::optional<int> status = app::answer_version(argc, argv, program_name))
        return *status;
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    io::OutputParts parts;
    parts.run.started = std::chrono::system_clock::now();
    const auto lap = [&] {
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
    };
    io::JsonValue output;
    int status = success_exit_status;
    try {
        parts.provenance = io::provenance_record(program_name, io::JsonValue(), back_end());
        if (argc != 2)
            throw Error(ErrorKind::invalid_input,
                        "usage: mahoqc-gausslet-scf <input.json>, or mahoqc-gausslet-scf - to read "
                        "the input from standard input");
        io::JsonValue results = run(argv[1], parts);
        lap();
        output = io::success_document(parts, std::move(results));
    } catch (...) {
        const io::ErrorReport report = io::error_report(std::current_exception());
        lap();
        try {
            output = io::error_document(parts, report);
        } catch (const std::exception& error) {
            std::cerr << program_name << ": cannot write the error document: " << error.what()
                      << '\n';
            return failure_exit_status;
        }
        status = failure_exit_status;
    }
    std::cout << io::write_json(output);
    std::cout.flush();
    if (!std::cout) {
        std::cerr << program_name << ": cannot write the output document\n";
        return failure_exit_status;
    }
    return status;
}

// An output document of mahoqc-gausslet-scf against direct calls of the modules with the same
// request (docs/verification/gausslet-executable.md, "Tests"). The requests stand here a second
// time, apart from the inputs in test_gausslet_scf.py. Every number is compared in every bit: equal
// numbers have equal text, and files equal checksums.
//
// usage: test_gausslet_scf_output BITS CASE DOCUMENT DIRECTORY
//
// DIRECTORY is empty; the files of the direct calls are written there.
//
//        test_gausslet_scf_output texts
//
// The warning on the levels and the texts of a solution that is not converged, for made-up results.
#include "../../common/gausslet_data.hpp"
#include "../../common/gausslet_line.hpp"
#include "../report.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/system/elements.hpp"

#include <array>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using namespace mahoqc;
using gausslet_product::SiteLabels;

struct Case {
    std::string_view name;
    std::vector<std::pair<int, const char*>> nuclei; // charge and place on the z axis, bohr
    std::vector<std::pair<Index, const char*>> start;
    std::optional<std::array<SiteLabels, 3>> sites; // or the margin 4
    std::array<const char*, 3> sum;
    Index more_sites, more_nodes, charge;
    bool dense, both;
    const char *core, *shift;
    Index bits = 0; // of the integrals, 0 for 12 in binary32 and 20 in the others
};
constexpr std::array<const char*, 3> fine{"1e-3", "40", "200"}, few{"0.5", "12", "100"};
constexpr std::array<SiteLabels, 3> cube{{{-1, 1}, {-1, 1}, {-1, 1}}},
    five{{{-2, 2}, {-2, 2}, {-2, 2}}}, uneven{{{-1, 1}, {-2, 2}, {-1, 3}}};
const std::vector<Case> cases{
    {"S1", {{2, "0"}}, {{0, "2"}, {0, "1"}}, {}, fine, 0, 0, 0, false, true, "1", "0.125"},
    {"S2",
     {{1, "0"}, {1, "1.4"}},
     {{0, "1.2"}, {1, "1.2"}, {0, "0.8"}, {1, "0.8"}},
     {},
     fine,
     0,
     0,
     0,
     false,
     true,
     "1",
     "0.125"},
    {"S3", {{2, "0"}}, {{0, "2"}, {0, "1"}}, five, few, 6, 0, 0, true, true, "1", "0.125"},
    {"S4",
     {{4, "0"}},
     {{0, "3.7"}, {0, "2"}, {0, "1"}, {0, "0.6"}},
     {},
     fine,
     0,
     0,
     0,
     false,
     true,
     "1",
     "0.125"},
    // Every other key away from its default: LiH with two electrons more, H off the sites
    // (`first`) and beyond the last one, axes of three lengths.
    {"S8",
     {{3, "0"}, {1, "1.3"}},
     {{0, "2.7"}, {1, "0.7"}, {0, "1.4"}},
     uneven,
     few,
     8,
     2,
     -2,
     false,
     false,
     "0.9",
     "0.25"},
    {"S9", {{2, "0"}}, {{0, "2"}, {0, "1"}}, cube, few, 4, 0, 0, false, true, "1", "0.125", 10}};

void expect(bool good, const std::string& what) {
    if (!good)
        throw std::runtime_error("Not equal: " + what);
}

// The member at a path like "basis.axes[0].sites.first".
const io::JsonValue& at(const io::JsonValue& root, const std::string& path) {
    const io::JsonValue* now = &root;
    for (std::size_t i = 0; now != nullptr && i < path.size();) {
        if (path[i] == '[') {
            const std::size_t end = path.find(']', i);
            now = &now->elements().at(std::stoul(path.substr(i + 1, end - i - 1)));
            i = end + 1;
        } else {
            i += path[i] == '.' ? 1 : 0;
            const std::size_t end = std::min(path.find_first_of(".[", i), path.size());
            now = now->find(path.substr(i, end - i));
            i = end;
        }
    }
    expect(now != nullptr, "member " + path);
    return *now;
}

template <RealScalar Real, RealScalar Work>
void compare(const Case& which, const io::JsonValue& document, const std::string& directory) {
    const auto dec = [](const char* text) -> Real { return parse_decimal<Real>(text); };
    io::SystemInput<Real> input;
    for (const auto& [z, place] : which.nuclei) {
        io::Atom<Real> atom;
        atom.element = std::string(system::element_symbol(z));
        atom.position = {Real(0), Real(0), dec(place)};
        input.geometry.atoms.push_back(std::move(atom));
    }
    input.charge = which.charge;
    input.multiplicity = 1;
    const auto molecule = system::make_molecule(input);
    gausslet_product::ProductRequest<Real> request{};
    request.strength = dec("0.6");
    request.core = dec(which.core);
    request.spacing = Real(10);
    request.box = Real(4);
    if (which.sites.has_value())
        request.box = *which.sites;
    request.alignment.fill(which.both ? gausslet_product::OnSites::both
                                      : gausslet_product::OnSites::first);
    const Index usual = scalar_traits<Real>::name == "binary32" ? 12 : 20;
    request.accuracy = {which.bits > 0 ? which.bits : usual, which.more_sites, which.more_nodes};
    request.sum = {dec(which.sum[0]), dec(which.sum[1]), dec(which.sum[2])};
    const auto line = app::gausslet_line<Work>("w652-1");
    const auto plan = gausslet_product::plan<Work>(molecule, request);
    const auto factors =
        gausslet_product::add_interaction(gausslet_product::prepare_one_body(plan, line.line));
    // The threshold in effect; its value is tested with the keys.
    const Real threshold = io::read_real<Real>(at(document, "thresholds.gausslet_residual"), "");
    std::vector<gausslet_scf::StartFunction<Real>> start;
    for (const auto& [atom, exponent] : which.start)
        start.push_back({atom, dec(exponent)});
    const gausslet_scf::ClosedShellRequest<Real> solve{
        std::move(start), threshold, dec(which.shift), 24, 40, true, Index(1) << 30};
    const auto solved = gausslet_scf::solve_closed_shell(factors, molecule, solve);
    expect(solved.outcome == gausslet_scf::Outcome::converged, "outcome");
    const gausslet_scf::ClosedShellSolution<Real, Work>& solution = solved.solution.value();

    const io::JsonValue results = at(document, "results");
    const auto energy = [&](const std::string& path, const auto& x) {
        expect(at(results, path) == io::quantity(x, "hartree"), path);
    };
    const auto maybe = [&](const std::string& path, const auto& x) {
        if (x.has_value())
            energy(path, *x);
        else
            expect(at(results, path).is_null(), path);
    };
    const auto integer = [&](const std::string& path, Index x) {
        expect(at(results, path) == io::JsonValue::integer(x), path);
    };
    const auto real = [&](const std::string& path, const auto& x) {
        expect(at(results, path) == io::real_value(x), path);
    };
    const auto& e = solution.energy;
    energy("energy.total", e.total());
    energy("energy.nuclear_repulsion", e.nuclear);
    energy("energy.one_electron", e.one_electron);
    energy("energy.two_electron", Real(e.coulomb + e.exchange));
    energy("energy.kinetic", e.kinetic);
    energy("energy.coulomb", e.coulomb);
    energy("energy.exchange", e.exchange);
    const Index occupied = solution.epsilon.rows();
    integer("electron_counts.n_alpha", occupied);
    integer("electron_counts.n_beta", occupied);
    integer("orbitals.spatial.energies.shape[0]", occupied);
    Real before(0);
    for (Index b = 0; b < occupied; ++b) {
        const std::string place = "[" + std::to_string(b) + "]";
        integer("orbitals.spatial.occupations" + place, 2);
        for (Index a = 0; a < occupied; ++a)
            real("orbitals.spatial.fock.values[" + std::to_string(a + occupied * b) + "]",
                 solution.epsilon(a, b));
        // The trace, for one orbital the element itself, and the order.
        const Real level =
            io::read_real<Real>(at(results, "orbitals.spatial.energies.values" + place), "");
        expect(b == 0 || level >= before, "order of the levels");
        before = level;
    }
    if (occupied == 1)
        real("orbitals.spatial.energies.values[0]", solution.epsilon(0, 0));
    if (occupied == 2) { // the roots of the characteristic polynomial
        const Real half = (solution.epsilon(0, 0) + solution.epsilon(1, 1)) / 2;
        const Real apart = (solution.epsilon(0, 0) - solution.epsilon(1, 1)) / 2;
        const Real cross = (solution.epsilon(0, 1) + solution.epsilon(1, 0)) / 2;
        const Real root = math::sqrt(Real(apart * apart + cross * cross));
        const Real limit = 64 * scalar_traits<Real>::epsilon() * (math::abs(half) + root);
        for (const int sign : {-1, 1}) {
            const Real level =
                io::read_real<Real>(at(results, sign < 0 ? "orbitals.spatial.energies.values[0]"
                                                         : "orbitals.spatial.energies.values[1]"),
                                    "");
            expect(math::abs(Real(level - half - Real(sign) * root)) <= limit, "levels");
        }
    }

    energy("solver.residual", solution.residual);
    integer("solver.applications.one_body", solved.applications.one_body);
    integer("solver.applications.interaction", solved.applications.interaction);
    integer("solver.applications.rounding.one_body", solved.rounding_applications.one_body);
    integer("solver.applications.rounding.interaction", solved.rounding_applications.interaction);
    expect(at(results, "solver.updates").elements().size() == solved.history.size(), "updates");
    for (std::size_t k = 0; k < solved.history.size(); ++k) {
        const auto& row = solved.history[k];
        const std::string place = "solver.updates[" + std::to_string(k) + "].";
        integer(place + "vectors", row.vectors);
        expect(at(results, place + "restarted").boolean_value() == row.restarted, "restarted");
        expect(at(results, place + "accepted").boolean_value() == row.accepted, "accepted");
        maybe(place + "energy", row.energy);
        maybe(place + "residual", row.residual);
        maybe(place + "inside", row.inside);
        maybe(place + "noise", row.noise);
        maybe(place + "occupied", row.occupied);
        maybe(place + "empty", row.empty);
    }
    const std::string arrays = "error_estimates.arrays.", rounding = "error_estimates.rounding.";
    energy(arrays + "kinetic", solution.errors.kinetic);
    energy(arrays + "attraction", solution.errors.attraction);
    energy(arrays + "metric", solution.errors.metric);
    energy(arrays + "interaction", solution.errors.interaction);
    energy(arrays + "weights", solution.errors.weights);
    energy(arrays + "total", solution.errors.arrays());
    energy("error_estimates.orthonormality", solution.errors.orthonormality);
    energy("error_estimates.convergence", solution.convergence);
    energy(rounding + "typical", *solved.history.back().noise);
    maybe(rounding + "energy", solution.rounding.energy);
    maybe(rounding + "residual", solution.rounding.residual);

    integer("basis.functions", plan.sizes().functions);
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& axis = plan.axes()[i];
        const std::string place = "basis.axes[" + std::to_string(i) + "].";
        expect(at(results, place + "axis").string_value() == std::string(1, "xyz"[i]), "axis");
        real(place + "strength", *axis.map.strength);
        expect(at(results, place + "spacing") == io::quantity(axis.map.spacing, "bohr"), "spacing");
        integer(place + "sites.first", axis.sites.first);
        integer(place + "sites.last", axis.sites.last);
        for (std::size_t a = 0; a < axis.map.centers.size(); ++a) {
            const std::string element = ".values[" + std::to_string(a) + "]";
            real(place + "centers" + element, axis.map.centers[a]);
            real(place + "cores" + element, axis.map.cores[a]);
        }
        expect(at(results, place + "nearest_site").elements().size() == which.nuclei.size(),
               "distances of the nuclei");
        // The least distance over all sites that the basis has.
        const gausslet::CoordinateMap<Real, Work> map(axis.map);
        for (std::size_t a = 0; a < which.nuclei.size(); ++a) {
            const Work u =
                map.reference(math::convert<Work>(molecule.nuclei()[a].position[i])).value;
            Work least = math::abs(Work(u - math::from_integer<Work>(axis.sites.first)));
            for (Index j = axis.sites.first; j <= axis.sites.last; ++j)
                least = math::min(least, Work(math::abs(Work(u - math::from_integer<Work>(j)))));
            real(place + "nearest_site[" + std::to_string(a) + "]", least);
        }
    }

    // The larger of the needs of the solver and of the export.
    const auto& sizes = plan.sizes();
    const Index arrays_of = sizes.factor_bytes + sizes.pair_bytes + sizes.grouped_bytes;
    const Index solving = gausslet_scf::closed_shell_sizes(plan, &line.line, molecule, solve).total;
    const Index vectors = sizes.functions * occupied * stored_bytes<Real>();
    integer("memory.planned_bytes",
            std::max(arrays_of + solving,
                     3 * arrays_of + vectors + (which.dense ? 3 * sizes.dense_bytes : 0)));

    // The export of the same factors, with files of the same names in another directory.
    io::OutputOptions output;
    output.directory = directory;
    output.prefix = at(document, "input.output.prefix").string_value();
    const std::optional<Index> dense =
        which.dense ? std::optional<Index>(plan.sizes().dense_bytes) : std::nullopt;
    const auto data = gausslet_product::export_hamiltonian(
        molecule, factors, gausslet_product::ExportRequest<Real>{line.bank, "", dense});
    const app::HamiltonianDocument mine = app::write_hamiltonian(data, output);
    for (const io::JsonMember& member : mine.value.members())
        expect(at(results, "hamiltonian." + member.key) == member.value,
               "hamiltonian." + member.key);
    expect(at(results, "hamiltonian").members().size() == mine.value.members().size(),
           "members of the Hamiltonian");
    expect(at(results, "orbitals.spatial.coefficients") ==
               app::stage_orbitals(solution.orbitals, output).description(),
           "orbitals");
    std::cout << which.name << ": " << format_decimal(e.total()) << " hartree, "
              << mine.files.size() + 1 << " files\n";
}

int run(int bits, std::string_view name, const io::JsonValue& document,
        const std::string& directory) {
    for (const Case& which : cases) {
        if (which.name != name)
            continue;
        if (bits == 24)
            compare<Binary32, Binary64>(which, document, directory);
        else if (bits == 53)
            compare<Binary64, Binary64>(which, document, directory);
#if defined(MAHOQC_ENABLE_BINARY128)
        else if (bits == 113)
            compare<Binary128, Binary128>(which, document, directory);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        else if (bits == 256)
            compare<MultiPrecision, MultiPrecision>(which, document, directory);
#endif
        else
            return 2;
        return 0;
    }
    return 2;
}

template <RealScalar Real> void texts() {
    using namespace app::gausslet_program;
    using gausslet_scf::Outcome;
    using gausslet_scf::StallReason;
    gausslet_scf::ClosedShellUpdate<Real> row{3,           false, Real(-1), Real(1), Real(-2),
                                              Real(1) / 8, {},    Real(1),  true};
    const auto warnings = [&]() -> std::size_t {
        std::vector<std::string> result;
        warn_of_solution(row, result);
        expect(result.back() == "Stability of the RHF solution was not tested", "last warning");
        expect(result.size() == 1 || result.front().starts_with("An empty level of the trial"),
               "warning on the levels");
        return result.size();
    };
    expect(warnings() == 1, "levels in order");
    row.empty = Real(-2);
    expect(warnings() == 2, "an empty level below");
    row.empty.reset();
    expect(warnings() == 1, "no empty level");

    gausslet_scf::ClosedShell<Real, Real> solved{};
    const auto refused = [&](const std::string& part, const std::string& end) {
        try {
            refuse_unconverged(solved, Real(1) / 16);
        } catch (const Error& error) {
            const std::string text = error.what();
            expect(error.kind() == ErrorKind::not_converged && error.location().empty() &&
                       text.find(part) != std::string::npos && text.find(end) != std::string::npos,
                   text);
        }
    };
    solved.outcome = Outcome::stalled;
    solved.reason = StallReason::small_problem;
    refused("stalled, small_problem", "updates: 0; none was accepted");
    solved.history = {row, row};
    solved.history[1].accepted = false;
    solved.history[1].energy = Real(7);
    const std::string last = "updates: 2; residual 1.25e-01 hartree with the threshold 6.25e-02, "
                             "last accepted energy -2e+00 hartree";
    refused("stalled, small_problem", last);
    solved.reason = StallReason::orthonormality;
    refused("stalled, orthonormality", last);
    solved.reason = StallReason::energy_rise;
    refused("stalled, energy_rise", last);
    solved.reason = StallReason::no_direction;
    refused("stalled, no_direction", last);
    solved.outcome = Outcome::limit_reached;
    refused("limit_reached", last);
}
} // namespace

int main(int argc, char** argv) try {
    if (argc == 2 && std::string_view(argv[1]) == "texts") {
        texts<Binary64>();
        return 0;
    }
    if (argc != 5)
        return 2;
    // As the program without `numerics.threads`; the bits of a sum depend on the number of threads.
    linalg::set_backend_threads(1);
    establish_numerical_context({256});
    return run(std::stoi(argv[1]), argv[2], io::read_json_file(argv[3]), argv[4]);
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

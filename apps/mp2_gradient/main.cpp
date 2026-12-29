// The gradient of the second-order energy and its density matrices for one geometry: the SCF of
// mahoqc-scf, then mp2_gradient_run (docs/design/mp2-gradients.md, "mahoqc-mp2-gradient").
#include <array>
#include <string_view>

namespace {
constexpr std::string_view program_name = "mahoqc-mp2-gradient";
constexpr std::array<std::string_view, 2> restart_programs{"mahoqc-scf", "mahoqc-scf-gradient"};
constexpr std::string_view restart_source_description = "mahoqc-scf or mahoqc-scf-gradient";
} // namespace

// clang-format off: each file uses the ones before it.
#include "../common/scf_driver.hpp"
#include "../common/gradient_report.hpp"
#include "../common/mp2_gradient.hpp"
#include "mahoqc/linalg/operations.hpp"

namespace {
#include "../common/reference_checks.hpp"
#include "../common/mp2_report.hpp"
#include "../common/staged_files.hpp"
#include "input.hpp"
#include "report.hpp"
// clang-format on

struct Mp2GradientExtension {
    static constexpr std::initializer_list<std::string_view> sections{"mp2", "mp2_gradient"};
    static constexpr std::initializer_list<std::string_view> threshold_names{
        "overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance",
        "mp2_response"};

    template <mahoqc::RealScalar R>
    Request<R> before_scf(const io::Input<R>& input, const mahoqc::scf::ScfOptions<R>&,
                          io::OutputParts& parts,
                          const mahoqc::system::Molecule<R>& molecule) const {
        const Mp2Options mp2 = mp2_controls(input, parts, molecule);
        return gradient_controls(input, parts, mp2);
    }

    template <mahoqc::RealScalar R>
    std::function<void(JsonValue&)> operator()(const ScfContext<R>& ctx,
                                               const Request<R>& request) const {
        const auto [group, enforce] = gradient_group(ctx.spatial);
        const mahoqc::scf_gradient::GradientProblem<R> problem{ctx.molecule,
                                                               ctx.basis,
                                                               ctx.kind,
                                                               ctx.problem,
                                                               ctx.result,
                                                               ctx.options.method,
                                                               ctx.options.overlap_eigenvalue,
                                                               group,
                                                               enforce};
        const auto reduction =
            mahoqc::scf::reduce_overlap<R>(ctx.problem.overlap, ctx.options.overlap_eigenvalue);
        const bool symmetric = ctx.spatial.enabled;
        const app::Mp2GradientPoint<R> point{problem, ctx.options, reduction,
                                             symmetric ? &ctx.spatial.adapted : nullptr,
                                             symmetric ? &ctx.spatial.catalogue : nullptr};
        auto run = app::mp2_gradient_run<R>(point, request.run);

        auto checks = JsonValue::array(), limits = JsonValue::array(), order_two = JsonValue();
        add_checks(checks, limits, run.checks);
        DensityFiles<R> files(request, ctx.output);
        if (request.run.max_order == 2) {
            order_two = JsonValue::object();
            app::mp2_order_two<R>(
                point, run,
                [&](posthf::Mp2Matrices kind, const rdm::DensityMatrix<R>& density,
                    const posthf::Mp2OrderTwoValues<R>& values) {
                    auto& record = order_two.add(kind == posthf::Mp2Matrices::relaxed ? "relaxed"
                                                                                      : "unrelaxed",
                                                 JsonValue::object());
                    record.add("energy", hartree(values.energy));
                    record.add("target", hartree(values.target));
                    record.add("whole_trace", io::quantity(values.whole_trace, dimensionless));
                    add_checks(checks, limits, values.checks);
                    files.stage_order_two(kind, density);
                });
        }
        files.stage_order_one(point, run);

        // Every member is made before the first final name.
        auto members = JsonValue::object();
        auto& thresholds = ctx.parts.thresholds;
        members.add("mp2",
                    mp2_record(run.energy, {ctx.result.n_alpha, ctx.result.n_beta}, thresholds));
        const auto& gradient = run.gradient;
        members.add("geometry", geometry_record(ctx.molecule));
        members.add("gradient", gradient_quantity(gradient.total));
        auto& terms = members.add("gradient_terms", JsonValue::object());
        auto& reference = terms.add("hartree_fock", JsonValue::object());
        add_gradient_terms(reference, gradient.reference);
        reference.add("total", gradient_quantity(gradient.reference.total));
        terms.add("correlation", correlation_terms(gradient));
        add_gradient_diagnostics(members, gradient.diagnostics);

        const auto& response = run.response;
        thresholds.add("gradient_symmetry", io::scalar_value(gradient.covariance_gate));
        thresholds.add("mp2_response", io::scalar_value(response.response.threshold));
        thresholds.add("mp2_response_resolution", io::scalar_value(response.response.resolution));
        thresholds.add("mp2_density", std::move(limits));

        auto& record = members.add("mp2_gradient", JsonValue::object());
        record.add("energy_correction", hartree(response.energy_correction));
        record.add("corrected_energy", hartree(run.corrected_energy));
        record.add("condition_residual", hartree(response.measured.coupling));
        record.add("response", response_record(response.response, rotations(run.reference)));
        auto& density = record.add("density", JsonValue::object());
        density.add("max_order", JsonValue::integer(request.run.max_order));
        auto& frame = density.add("frame", JsonValue::object());
        const bool uhf = ctx.options.method == mahoqc::scf::Method::uhf;
        for (const char* spin : spin_names)
            frame.add(spin,
                      JsonValue::string(std::string("coefficients_") + (uhf ? spin : "spatial")));
        frame.add("orbitals", JsonValue::integer(ctx.result.coefficients.columns()));
        auto& natural = density.add("natural_occupations", JsonValue::object());
        natural.add("unrelaxed", occupation_record(run.occupations[0]));
        natural.add("relaxed", occupation_record(run.occupations[1]));
        density.add("species_defect", species_record(run));
        density.add("order_two", std::move(order_two));
        density.add("checks", std::move(checks));
        density.add("side_cars", files.descriptions());
        record.add("memory", memory_record(run));

        std::vector<std::string> warnings;
        const bool rohf = ctx.options.method == mahoqc::scf::Method::rohf;
        if (rohf)
            warnings.assign(rohf_mp2_warnings.begin(), rohf_mp2_warnings.end());
        warnings.insert(warnings.end(), gradient.warnings.begin(), gradient.warnings.end());
        if (!rohf)
            warnings.push_back(std::string("stability of the ") + (uhf ? "UHF" : "RHF") +
                               " solution was not tested");
        warnings.insert(warnings.end(), response.warnings.begin(), response.warnings.end());

        // Last of the calculation, and before the driver writes any file.
        files.publish();
        return [members = std::move(members), warnings = std::move(warnings),
                &parts = ctx.parts](JsonValue& results) {
            for (const auto& member : members.members())
                results.add(member.key, member.value);
            parts.warnings.insert(parts.warnings.end(), warnings.begin(), warnings.end());
        };
    }
};
} // namespace

int main(int argc, char** argv) { return scf_driver_main(argc, argv, Mp2GradientExtension{}); }

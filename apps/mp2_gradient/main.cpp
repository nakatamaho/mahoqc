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
#include "../common/mp2_gradient_report.hpp"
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

        const bool uhf = ctx.options.method == mahoqc::scf::Method::uhf;
        DensityParts density;
        density.frame = coefficient_frame(uhf, ctx.result.coefficients.columns());
        add_checks(density.checks, density.limits, run.checks);
        DensityFiles<R> files(request, ctx.output);
        if (request.run.max_order == 2) {
            density.order_two = JsonValue::object();
            app::mp2_order_two<R>(
                point, run,
                [&](posthf::Mp2Matrices kind, const rdm::DensityMatrix<R>& matrix,
                    const posthf::Mp2OrderTwoValues<R>& values) {
                    auto& record =
                        density.order_two.add(kind == posthf::Mp2Matrices::relaxed ? "relaxed"
                                                                                   : "unrelaxed",
                                              JsonValue::object());
                    record.add("energy", hartree(values.energy));
                    record.add("target", hartree(values.target));
                    record.add("whole_trace", io::quantity(values.whole_trace, dimensionless));
                    add_checks(density.checks, density.limits, values.checks);
                    files.stage_order_two(kind, matrix);
                });
        }
        files.stage_order_one(point, run);
        density.side_cars = files.descriptions();

        // Every member is made before the first final name.
        auto members = JsonValue::object();
        auto& thresholds = ctx.parts.thresholds;
        members.add("mp2",
                    mp2_record(run.energy, {ctx.result.n_alpha, ctx.result.n_beta}, thresholds));
        const auto& gradient = run.gradient;
        members.add("geometry", geometry_record(ctx.molecule));
        members.add("gradient", gradient_quantity(gradient.total));
        members.add("gradient_terms", gradient_terms_record(gradient));
        add_gradient_diagnostics(members, gradient.diagnostics);
        members.add("mp2_gradient", mp2_gradient_record(run, std::move(density), thresholds));

        std::vector<std::string> warnings;
        const bool rohf = ctx.options.method == mahoqc::scf::Method::rohf;
        if (rohf)
            warnings.assign(rohf_mp2_warnings.begin(), rohf_mp2_warnings.end());
        warnings.insert(warnings.end(), gradient.warnings.begin(), gradient.warnings.end());
        if (!rohf)
            warnings.push_back(stability_warning(uhf));
        warnings.insert(warnings.end(), run.response.warnings.begin(), run.response.warnings.end());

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

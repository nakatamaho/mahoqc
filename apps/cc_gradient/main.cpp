// The gradient of CCSD or CCSD(T) and its density matrices for one geometry: the SCF of mahoqc-scf,
// then cc_gradient_run (docs/design/cc-gradients.md, "mahoqc-cc-gradient").
#include <array>
#include <string_view>

namespace {
constexpr std::string_view program_name = "mahoqc-cc-gradient";
constexpr std::array<std::string_view, 2> restart_programs{"mahoqc-scf", "mahoqc-scf-gradient"};
constexpr std::string_view restart_source_description = "mahoqc-scf or mahoqc-scf-gradient";
} // namespace

// clang-format off: each file uses the ones before it.
#include "../common/scf_driver.hpp"
#include "../common/gradient_report.hpp"
#include "../common/cc_gradient.hpp"
#include "mahoqc/linalg/operations.hpp"

namespace {
namespace cc = mahoqc::cc;
#include "../common/reference_checks.hpp"
#include "../common/correlated_report.hpp"
#include "../common/staged_files.hpp"
#include "../common/density_files.hpp"
#include "../common/cc_input.hpp"
#include "../common/cc_report.hpp"
#include "../common/cc_gradient_input.hpp"
#include "../common/cc_gradient_report.hpp"
#include "input.hpp"
// clang-format on

// Of every run: nothing in it tells one solution of the coupled-cluster equations from another.
constexpr const char* solution_warning =
    "The coupled-cluster solution was reached from zero amplitudes; no check identifies it among "
    "several solutions.";

struct CcGradientExtension {
    static constexpr std::initializer_list<std::string_view> sections{"cc", "cc_gradient"};
    static constexpr std::initializer_list<std::string_view> threshold_names{
        "overlap_eigenvalue", "energy_change",    "orbital_gradient", "symmetry_distance",
        "cc_residual",        "cc_energy_change", "cc_multipliers",   "cc_response"};

    template <mahoqc::RealScalar R>
    Request<R> before_scf(const io::Input<R>& input, const mahoqc::scf::ScfOptions<R>& options,
                          io::OutputParts& parts,
                          const mahoqc::system::Molecule<R>& molecule) const {
        return gradient_controls(input, options.method, parts, molecule.electron_counts());
    }

    template <mahoqc::RealScalar R>
    std::function<void(JsonValue&)> operator()(const ScfContext<R>& ctx,
                                               const Request<R>& request) const {
        const app::CcGradientOptions<R> options = complete_thresholds(
            ctx.input, ctx.result.coefficients.columns(), request.gradient, ctx.parts);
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
        const app::CorrelatedPoint<R> point{problem, ctx.options, reduction,
                                            symmetric ? &ctx.spatial.adapted : nullptr,
                                            symmetric ? &ctx.spatial.catalogue : nullptr};
        auto run = app::cc_gradient_run<R>(point, options);

        DensityParts density;
        density.frame = coefficient_frame(ctx.options.method == mahoqc::scf::Method::uhf,
                                          ctx.result.coefficients.columns());
        add_checks(density.checks, density.limits, run.checks);
        DensityFiles<R> files(request.density, ctx.output, "cc");
        if (options.max_order == 2)
            app::cc_order_two<R>(point, run, order_two_use(density, files));
        files.stage_order_one(point, run.reference.full, run.correction, run.response);
        density.side_cars = files.descriptions();

        // Every member is made before the first final name.
        auto members = JsonValue::object();
        auto& thresholds = ctx.parts.thresholds;
        members.add("cc", cc_record(request.gradient.cc, run,
                                    {ctx.result.n_alpha, ctx.result.n_beta}, thresholds));
        const auto& gradient = run.gradient;
        members.add("geometry", geometry_record(ctx.molecule));
        members.add("gradient", gradient_quantity(gradient.total));
        members.add("gradient_terms", gradient_terms_record(gradient));
        add_gradient_diagnostics(members, gradient.diagnostics);
        members.add("cc_gradient",
                    cc_gradient_record(run, options, std::move(density), thresholds));

        std::vector<std::string> warnings;
        if (ctx.options.method != mahoqc::scf::Method::rhf)
            warnings.push_back(cc_spin_warning);
        warnings.insert(warnings.end(), gradient.warnings.begin(), gradient.warnings.end());
        warnings.push_back(stability_warning(ctx.options.method));
        warnings.insert(warnings.end(), run.response.warnings.begin(), run.response.warnings.end());
        warnings.push_back(solution_warning);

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

int main(int argc, char** argv) { return scf_driver_main(argc, argv, CcGradientExtension{}); }

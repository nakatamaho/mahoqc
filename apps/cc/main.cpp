// M9: a fresh RHF, UHF or ROHF reference, then CCSD or CCSD(T) (docs/design/cc.md).
#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/cc/diagnostics.hpp"
#include "mahoqc/cc/triples.hpp"

#include <array>
#include <clocale>
#include <string_view>

namespace {
constexpr std::string_view program_name = "mahoqc-cc";
constexpr std::array<std::string_view, 1> restart_programs{"mahoqc-scf"};
constexpr std::string_view restart_source_description = "mahoqc-scf";
} // namespace

#include "../common/scf_driver.hpp"

namespace {
namespace cc = mahoqc::cc;
// clang-format off: the last uses the others.
#include "../common/reference_checks.hpp"
#include "input.hpp"
#include "report.hpp"
// clang-format on

struct CcExtension {
    static constexpr std::initializer_list<std::string_view> sections{"cc"};
    static constexpr std::initializer_list<std::string_view> threshold_names{
        "overlap_eigenvalue", "energy_change", "orbital_gradient",
        "symmetry_distance",  "cc_residual",   "cc_energy_change"};

    template <mahoqc::RealScalar Real>
    Request<Real> before_scf(const io::Input<Real>& input,
                             const mahoqc::scf::ScfOptions<Real>& options, io::OutputParts& parts,
                             const mahoqc::system::Molecule<Real>& molecule) const {
        return controls(input, options.method, parts, molecule.electron_counts());
    }

    template <mahoqc::RealScalar Real>
    std::function<void(JsonValue&)> operator()(const ScfContext<Real>& ctx,
                                               const Request<Real>& read) const {
        Request<Real> request = read;
        complete_residual(ctx.input, ctx.result.coefficients.columns(), request.solver, ctx.parts);
        // The group and the labels after any descent of the SCF.
        const Spatial<Real>& spatial = ctx.spatial;
        const cc::WorkingGroup<Real> group{spatial.enabled ? &spatial.adapted : nullptr,
                                           spatial.enabled ? &spatial.catalogue : nullptr};
        const auto reference = cc::make_reference<Real>(
            ctx.problem, ctx.options, ctx.result, request.formulation, request.frozen_core, group);
        const cc::AoBackend<Real> backend(reference.one_body.view(), ctx.problem.eri);
        const auto calculate = [&]() -> Calculation<Real> {
            if (request.triples) {
                auto all = cc::solve_with_triples<Real>(reference, group, backend, request.solver);
                return {std::move(all.ccsd), std::move(all.forbidden), std::move(all.triples)};
            }
            auto ccsd = cc::solve<Real>(reference.space, backend, request.solver);
            auto forbidden = cc::check_forbidden<Real>(ccsd.amplitudes, reference, group);
            return {std::move(ccsd), std::move(forbidden), {}};
        };
        // Everything is computed and encoded before the driver writes a file.
        auto record =
            encode(request, reference, calculate(), ctx.result, ctx.options.method, ctx.parts);
        return [record = std::move(record)](JsonValue& results) mutable {
            results.add("cc", std::move(record));
        };
    }
};
} // namespace

int main(int argc, char** argv) {
    // The hostile test checks that the locale exists before it starts this program.
    if (std::getenv("MAHOQC_TEST_HOSTILE_LOCALE")) {
        std::setlocale(LC_ALL, "");
    }
    return scf_driver_main(argc, argv, CcExtension{});
}

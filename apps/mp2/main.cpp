// Fresh M3/M4 solve followed by conventional MP2 (docs/design/mp2.md).
#include "mahoqc/posthf/mp2.hpp"

#include <array>
#include <clocale>
#include <string_view>

namespace {
constexpr std::string_view program_name = "mahoqc-mp2";
constexpr std::array<std::string_view, 1> restart_programs{"mahoqc-scf"};
constexpr std::string_view restart_source_description = "mahoqc-scf";
} // namespace

#include "../common/scf_driver.hpp"

namespace {
#include "../common/reference_checks.hpp"
// clang-format off: it uses the one before.
#include "../common/mp2_report.hpp"
// clang-format on

struct Mp2Extension {
    static constexpr std::initializer_list<std::string_view> sections{"mp2"};

    template <mahoqc::RealScalar Real>
    Mp2Options before_scf(const io::Input<Real>& input, const mahoqc::scf::ScfOptions<Real>&,
                          io::OutputParts& parts, const mahoqc::system::Molecule<Real>& molecule) const {
        return mp2_controls(input, parts, molecule);
    }

    template <mahoqc::RealScalar Real>
    std::function<void(JsonValue&)> operator()(const ScfContext<Real>& ctx, const Mp2Options& options) const {
        const auto& sp = ctx.spatial;
        const mahoqc::posthf::Mp2Reference<Real> reference{ctx.problem, ctx.result, ctx.options,
            sp.enabled ? &sp.adapted : nullptr, sp.enabled ? &sp.catalogue : nullptr};
        // Complete calculation and encoding before the driver publishes even the guess copies.
        auto record = mp2_record(mahoqc::posthf::mp2(reference, options),
                                 {ctx.result.n_alpha, ctx.result.n_beta}, ctx.parts.thresholds);
        if (ctx.options.method == mahoqc::scf::Method::rohf) {
            for (const char* text : rohf_mp2_warnings) { ctx.parts.warnings.push_back(text); }
        }
        return [record = std::move(record)](JsonValue& results) mutable { results.add("mp2", std::move(record)); };
    }
};
} // namespace

int main(int argc, char** argv) {
    // The hostile test checks locale availability (skip 77) before launching us.
    if (std::getenv("MAHOQC_TEST_HOSTILE_LOCALE")) { std::setlocale(LC_ALL, ""); }
    return scf_driver_main(argc, argv, Mp2Extension{});
}

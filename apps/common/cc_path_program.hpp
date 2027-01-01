// CCSD and CCSD(T) along the path of mahoqc-optimize and mahoqc-frequencies
// (docs/design/cc-gradients.md, "Optimization and frequencies (part F)"). Included after
// path_program.hpp.
#pragma once

#include "cc_path.hpp"

namespace {
namespace cc = mahoqc::cc;
// clang-format off: each file uses the ones before it.
#include "cc_input.hpp"
#include "cc_report.hpp"
#include "cc_gradient_input.hpp"
#include "cc_gradient_report.hpp"
// clang-format on

template <mahoqc::RealScalar R> class CcPathProgram final : public PathProgram<R> {
  public:
    // The sections `cc` and `cc_gradient` and the four thresholds, in the order of
    // mahoqc-cc-gradient. `model` is the text of `method.correlation`. The options have the
    // thresholds that are known before the SCF, with the first terms of the defaults.
    CcPathProgram(const io::Input<R>& input, io::OutputParts& parts,
                  const mahoqc::system::Molecule<R>& molecule, mahoqc::scf::Method method,
                  const std::string& model)
        : request_(cc_gradient_controls(input, method, parts, molecule.electron_counts(), model,
                                        [](const JsonValue& echo) {
                                            refuse_density(echo, "cc_gradient",
                                                           "mahoqc-cc-gradient");
                                        })),
          options_(options_in_effect(input, 0, request_)) {}

    std::string name() const override { return "cc"; }
    R noise(const mahoqc::scf::ScfOptions<R>& scf) const override {
        return app::cc_gradient_noise<R>(scf.orbital_gradient, options_);
    }
    bool complete(const io::Input<R>& input, Index retained, io::OutputParts& parts) override {
        options_ = complete_thresholds(input, retained, request_, parts);
        return true;
    }
    grad::PathMethod<R> method() const override { return app::cc_path_method<R>(options_, store_); }
    // As mahoqc-cc-gradient: the spin first, the solution last.
    void add_warnings(std::vector<std::string>& warnings,
                      mahoqc::scf::Method method) const override {
        const auto of_gradient = std::ssize(store_->run(1)->gradient.warnings);
        warnings.insert(warnings.begin() + of_gradient, stability_warning(method));
        if (method != mahoqc::scf::Method::rhf)
            warnings.insert(warnings.begin(), cc_spin_warning);
        warnings.emplace_back(app::path_solution_warning);
    }
    JsonValue row(Index number) const override {
        const app::CcPathRow<R>& x = store_->rows().at(static_cast<std::size_t>(number - 1));
        return common_row(x, [&](JsonValue& record) {
            record.add("ccsd_total", hartree(x.ccsd_total));
            record.add("amplitude_iterations", JsonValue::integer(x.amplitude_iterations));
            record.add("amplitude_residual", hartree(x.amplitude_residual));
            record.add("multiplier_iterations", JsonValue::integer(x.multiplier_iterations));
            record.add("multiplier_residual", hartree(x.multiplier_residual));
            record.add("norms", norms_record(x.norms));
        });
    }
    JsonValue later_evaluations() const override {
        const app::CcPathSummary<R> later = store_->later_evaluations();
        auto record = JsonValue::object();
        record.add("total_amplitude_iterations", JsonValue::integer(later.amplitude_iterations));
        record.add("max_amplitude_residual", hartree(later.amplitude_residual));
        record.add("total_multiplier_iterations", JsonValue::integer(later.multiplier_iterations));
        record.add("max_multiplier_residual", hartree(later.multiplier_residual));
        record.add("max_norm_changes", norms_record(later.norm_changes));
        add_common_summary(record, later);
        return record;
    }
    PathPoint<R> point(Index number, const std::array<Index, 2>& occupied, JsonValue frame,
                       const R& noise, JsonValue& thresholds) const override {
        const app::CcGradientRun<R>& run = kept_run(store_->run(number), "CC");
        PathPoint<R> out{run.total, run.corrected_energy, &run.gradient, {}, {}};
        out.energy_parts = cc_record(request_.cc, run, occupied, thresholds);
        out.gradient_record =
            cc_gradient_record(run, options_, path_density<R>(run, std::move(frame)), thresholds);
        out.gradient_record.add("gradient_terms", gradient_terms_record(run.gradient));
        thresholds.add("gradient_noise", io::scalar_value(noise));
        return out;
    }

  private:
    static JsonValue norms_record(const app::CcNorms<R>& norms) {
        auto record = JsonValue::object();
        record.add("amplitude_singles", io::scalar_value(norms.amplitudes[0]));
        record.add("amplitude_doubles", io::scalar_value(norms.amplitudes[1]));
        record.add("multiplier_singles", io::scalar_value(norms.multipliers[0]));
        record.add("multiplier_doubles", io::scalar_value(norms.multipliers[1]));
        return record;
    }

    CcGradientRequest<R> request_;
    app::CcGradientOptions<R> options_;
    std::shared_ptr<app::CcPathStore<R>> store_ = std::make_shared<app::CcPathStore<R>>();
};

} // namespace

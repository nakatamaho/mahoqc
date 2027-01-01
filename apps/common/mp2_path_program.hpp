// MP2 along the path of mahoqc-optimize and mahoqc-frequencies (docs/design/mp2-gradients.md,
// "Optimization and frequencies (part E)"). Included after path_program.hpp.
#pragma once

#include "mp2_path.hpp"

namespace {
// clang-format off: each file uses the ones before it.
#include "mp2_report.hpp"
#include "mp2_gradient_report.hpp"
// clang-format on

template <mahoqc::RealScalar R> class Mp2PathProgram final : public PathProgram<R> {
  public:
    // The sections `mp2` and `mp2_gradient` and the threshold of the response, in the order of
    // mahoqc-mp2-gradient. `later_without_symmetry` as in Mp2PathOptions.
    Mp2PathProgram(const io::Input<R>& input, io::OutputParts& parts,
                   const mahoqc::system::Molecule<R>& molecule, bool later_without_symmetry) {
        const Mp2Options mp2 = mp2_controls(input, parts, molecule);
        options_.run.frozen_core = mp2.frozen_core;
        options_.run.memory_mib = mp2.memory_mib;
        mp2_gradient_controls(input, parts, options_.run, [](const JsonValue& echo) {
            refuse_density(echo, "mp2_gradient", "mahoqc-mp2-gradient");
        });
        options_.later_without_symmetry = later_without_symmetry;
    }

    std::string name() const override { return "mp2"; }
    R noise(const mahoqc::scf::ScfOptions<R>& scf) const override {
        return app::mp2_gradient_noise<R>(scf.orbital_gradient, options_.run.response_threshold);
    }
    grad::PathMethod<R> method() const override {
        return app::mp2_path_method<R>(options_, store_);
    }
    void add_warnings(std::vector<std::string>& warnings,
                      mahoqc::scf::Method method) const override {
        if (method == mahoqc::scf::Method::rohf) {
            warnings.insert(warnings.begin(), rohf_mp2_warnings.begin(), rohf_mp2_warnings.end());
        } else {
            const auto of_gradient = std::ssize(store_->run(1)->gradient.warnings);
            warnings.insert(warnings.begin() + of_gradient, stability_warning(method));
        }
    }
    JsonValue row(Index number) const override {
        return common_row(store_->rows().at(static_cast<std::size_t>(number - 1)),
                          [](JsonValue&) {});
    }
    JsonValue later_evaluations() const override {
        auto record = JsonValue::object();
        add_common_summary(record, store_->later_evaluations());
        return record;
    }
    PathPoint<R> point(Index number, const std::array<Index, 2>& occupied, JsonValue frame,
                       const R& noise, JsonValue& thresholds) const override {
        const app::Mp2GradientRun<R>& run = kept_run(store_->run(number), "MP2");
        PathPoint<R> out{run.energy.total, run.corrected_energy, &run.gradient, {}, {}};
        out.energy_parts = mp2_record(run.energy, occupied, thresholds);
        out.gradient_record =
            mp2_gradient_record(run, path_density<R>(run, std::move(frame)), thresholds);
        out.gradient_record.add("gradient_terms", gradient_terms_record(run.gradient));
        thresholds.add("gradient_noise", io::scalar_value(noise));
        return out;
    }

  private:
    app::Mp2PathOptions<R> options_;
    std::shared_ptr<app::Mp2PathStore<R>> store_ = std::make_shared<app::Mp2PathStore<R>>();
};

} // namespace

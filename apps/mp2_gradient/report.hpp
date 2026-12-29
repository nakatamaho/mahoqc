// Included in the application namespace: the members of the output that only this program has, and
// the density files (docs/design/mp2-gradients.md, "Output").
#pragma once

namespace app = mahoqc::app;
namespace posthf = mahoqc::posthf;
namespace rdm = mahoqc::rdm;

constexpr const char* dimensionless = "dimensionless";

template <mahoqc::RealScalar R>
JsonValue correlation_terms(const mahoqc::scf_gradient::CorrelatedGradient<R>& g) {
    auto terms = JsonValue::object();
    terms.add("one_electron", gradient_quantity(g.one_electron));
    terms.add("two_electron_separable", gradient_quantity(g.two_electron_separable));
    terms.add("two_electron_nonseparable", gradient_quantity(g.two_electron_nonseparable));
    terms.add("overlap", gradient_quantity(g.overlap));
    terms.add("truncation", gradient_quantity(g.truncation));
    return terms;
}

template <mahoqc::RealScalar R>
JsonValue response_record(const mahoqc::response_gradient::ResponseSolution<R>& response,
                          Index unknowns) {
    auto record = JsonValue::object();
    record.add("unknowns", JsonValue::integer(unknowns));
    record.add("iterations", JsonValue::integer(response.iterations));
    record.add("residual_checks", JsonValue::integer(response.residual_checks));
    record.add("residual", hartree(response.residual));
    record.add("max_multiplier", io::quantity(response.largest_multiplier, dimensionless));
    record.add("negative_curvature_observed", JsonValue::boolean(response.negative_curvature));
    record.add("near_singular_observed", JsonValue::boolean(response.near_singular));
    // Owner decision of 2026-12-27: no missing warning may be read as a stable solution.
    record.add("stability", JsonValue::string("not_tested"));
    return record;
}

// The rotations of the determinant: RHF one set, UHF both spins, ROHF pairs of its classes.
template <mahoqc::RealScalar R> Index rotations(const posthf::SpinReference<R>& reference) {
    if (reference.method == mahoqc::scf::Method::rohf) {
        const auto& c = reference.common;
        return c.virtuals * c.closed + c.virtuals * c.open + c.open * c.closed;
    }
    Index count = 0;
    for (const auto& spin : reference.spins)
        count += spin.occupied * (spin.coefficients.columns() - spin.occupied);
    return count;
}

inline JsonValue name_or_null(std::string_view name) {
    return name.empty() ? JsonValue() : JsonValue::string(name);
}

// The first five members of a record, which `thresholds` repeats.
template <mahoqc::RealScalar R> JsonValue check_names(const posthf::Mp2DensityCheck<R>& check) {
    auto record = JsonValue::object();
    record.add("check", JsonValue::string(check.check));
    record.add("matrix", JsonValue::string(check.matrix));
    record.add("spin", name_or_null(check.spin));
    record.add("removed_spin", name_or_null(check.removed_spin));
    record.add("part", name_or_null(check.part));
    return record;
}

// Appends the records and their limits.
template <mahoqc::RealScalar R>
void add_checks(JsonValue& records, JsonValue& limits,
                const std::vector<posthf::Mp2DensityCheck<R>>& checks) {
    for (const auto& check : checks) {
        const bool energy = check.check == "theta_trace" || check.check == "energy_one" ||
                            check.check == "energy_two";
        const JsonValue limit = io::quantity(check.limit, energy ? "hartree" : dimensionless);
        auto record = check_names(check);
        record.add("value", io::quantity(check.value, energy ? "hartree" : dimensionless));
        record.add("limit", limit);
        records.append(std::move(record));
        limits.append(check_names(check)).add("limit", limit);
    }
}

template <mahoqc::RealScalar R>
JsonValue occupation_record(const posthf::Mp2Occupations<R>& occupations) {
    const auto list = [](const mahoqc::linalg::Vector<R>& values) {
        return io::inline_array<R>({values.data(), static_cast<std::size_t>(values.size())},
                                   std::array<Index, 1>{values.size()}, dimensionless);
    };
    auto record = JsonValue::object();
    record.add("spin_summed", list(occupations.spin_summed));
    for (std::size_t s = 0; s < occupations.spins.size(); ++s)
        record.add(spin_names[s], list(occupations.spins[s]));
    return record;
}

// Null without symmetry.
template <mahoqc::RealScalar R> JsonValue species_record(const app::Mp2GradientRun<R>& run) {
    const auto& later = run.response.measured;
    if (!later.species_relaxed || !later.species_energy_weighted)
        return {};
    R unrelaxed(0);
    for (const auto& check : run.checks)
        if (check.check == "species")
            unrelaxed = mahoqc::math::max(unrelaxed, check.value);
    auto record = JsonValue::object();
    record.add("unrelaxed", io::quantity(unrelaxed, dimensionless));
    record.add("relaxed", io::quantity(*later.species_relaxed, dimensionless));
    record.add("energy_weighted", hartree(*later.species_energy_weighted));
    return record;
}

template <mahoqc::RealScalar R> JsonValue memory_record(const app::Mp2GradientRun<R>& run) {
    auto record = JsonValue::object();
    auto& phases = record.add("phases", JsonValue::object());
    Index peak = 0;
    const auto phase = [&](std::string_view name, Index least, Index planned) {
        auto& item = phases.add(name, JsonValue::object());
        item.add("minimum_bytes", JsonValue::integer(least));
        item.add("planned_bytes", JsonValue::integer(planned));
        peak = std::max(peak, planned);
    };
    // Only the energy uses more than it needs.
    phase("energy", run.plan.energy, run.energy.plan.peak_payload_bytes);
    phase("densities", run.plan.densities, run.plan.densities);
    phase("contraction", run.plan.contraction, run.plan.contraction);
    phase("order_two", run.plan.order_two, run.plan.order_two);
    record.add("peak_payload_bytes", JsonValue::integer(peak));
    return record;
}

// The density files. Those of order two are staged inside mp2_order_two, before the others, and
// get their final names after them.
template <mahoqc::RealScalar R> class DensityFiles {
  public:
    DensityFiles(const Request<R>& request, const io::OutputOptions& output)
        : request_(request), output_(output) {}

    void stage_order_two(posthf::Mp2Matrices kind, const rdm::DensityMatrix<R>& density) {
        const bool relaxed = kind == posthf::Mp2Matrices::relaxed;
        const auto file =
            relaxed ? MatrixFile::two_particle_relaxed : MatrixFile::two_particle_unrelaxed;
        if (request_.writes(file))
            keep(file, packed(two_, density, relaxed ? "mp2_rdm2_relaxed" : "mp2_rdm2_unrelaxed"));
    }

    void stage_order_one(const app::Mp2GradientPoint<R>& point, const app::Mp2GradientRun<R>& run) {
        if (request_.writes(MatrixFile::unrelaxed_mo) || request_.writes(MatrixFile::relaxed_mo)) {
            const posthf::Mp2DensityMatrices<R> matrices(run.reference, point.gradient.integrals,
                                                         point.reduction);
            if (request_.writes(MatrixFile::unrelaxed_mo))
                keep(MatrixFile::unrelaxed_mo,
                     packed(one_, matrices.density_one(run.densities.correction),
                            "mp2_rdm1_unrelaxed"));
            if (request_.writes(MatrixFile::relaxed_mo))
                keep(MatrixFile::relaxed_mo,
                     packed(one_, matrices.density_one(run.response.relaxed), "mp2_rdm1_relaxed"));
        }
        if (request_.writes(MatrixFile::relaxed_ao)) {
            // C n C^T with the coefficients that the output has, as for the files over orbitals;
            // the density of the SCF was formed before the last turn inside the occupied space.
            const auto& relaxed = run.response.relaxed_ao;
            const auto& scf = point.gradient.result;
            const auto spin = [&](std::size_t s) {
                const auto& c = s == 1 && scf.unrestricted ? scf.unrestricted->coefficients_beta
                                                           : scf.coefficients;
                return with_determinant(relaxed[s], c, s == 0 ? scf.n_alpha : scf.n_beta,
                                        run.response.spin_summed ? R(2) : R(1));
            };
            auto record = JsonValue::object();
            if (run.response.spin_summed) {
                record.add("total", matrix(spin(0), "density_mp2_relaxed_total", dimensionless));
            } else {
                const auto alpha = spin(0), beta = spin(1);
                auto total = alpha.clone();
                for (Index q = 0; q < total.columns(); ++q)
                    for (Index p = 0; p < total.rows(); ++p)
                        total(p, q) += beta(p, q);
                record.add("total", matrix(total, "density_mp2_relaxed_total", dimensionless));
                record.add("alpha", matrix(alpha, "density_mp2_relaxed_alpha", dimensionless));
                record.add("beta", matrix(beta, "density_mp2_relaxed_beta", dimensionless));
            }
            keep(MatrixFile::relaxed_ao, std::move(record));
        }
        // It has the part of the determinant already.
        if (request_.writes(MatrixFile::energy_weighted_ao))
            keep(MatrixFile::energy_weighted_ao,
                 matrix(run.response.energy_weighted, "density_mp2_energy_weighted", "hartree"));
    }

    JsonValue descriptions() const {
        auto record = JsonValue::object();
        for (std::size_t i = 0; i < matrix_file_names.size(); ++i)
            if (request_.files[i])
                record.add(matrix_file_names[i], descriptions_[i]);
        return record;
    }
    void publish() {
        one_.publish();
        two_.publish();
    }

  private:
    void keep(MatrixFile file, JsonValue description) {
        descriptions_[static_cast<std::size_t>(file)] = std::move(description);
    }
    JsonValue packed(StagedFiles& files, const rdm::DensityMatrix<R>& density,
                     std::string_view quantity) {
        const Index length = density.values().size();
        const std::span<const R> values(density.values().data(), static_cast<std::size_t>(length));
        return files.stage<R>({&values, 1}, std::array<Index, 1>{length}, dimensionless, quantity,
                              output_, io::SpinBlockPacking{density.order(), density.orbitals()});
    }
    JsonValue matrix(const mahoqc::linalg::Matrix<R>& m, std::string_view quantity,
                     std::string_view unit) {
        const std::span<const R> values(m.data(), static_cast<std::size_t>(m.rows() * m.columns()));
        return one_.stage<R>({&values, 1}, std::array<Index, 2>{m.rows(), m.columns()}, unit,
                             quantity, output_);
    }
    // C n C^T + D for the first `occupied` columns; one triangle for both, so that it is symmetric.
    static mahoqc::linalg::Matrix<R> with_determinant(const mahoqc::linalg::Matrix<R>& d,
                                                      const mahoqc::linalg::Matrix<R>& c,
                                                      Index occupied, const R& filling) {
        using enum mahoqc::linalg::Transpose;
        const Index k = d.rows();
        mahoqc::linalg::Matrix<R> out(k, k);
        const auto filled = c.block(0, 0, k, occupied);
        mahoqc::linalg::multiply(none, transpose, filling, filled, filled, R(0), out);
        for (Index q = 0; q < k; ++q)
            for (Index p = q; p < k; ++p)
                out(p, q) = out(q, p) = out(p, q) + d(p, q);
        return out;
    }

    const Request<R>& request_;
    const io::OutputOptions& output_;
    StagedFiles one_, two_;
    std::array<JsonValue, matrix_file_names.size()> descriptions_;
};

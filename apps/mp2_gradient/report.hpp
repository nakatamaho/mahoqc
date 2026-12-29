// Included in the application namespace: the density files (docs/design/mp2-gradients.md, "Output").
#pragma once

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

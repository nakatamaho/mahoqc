// The density matrices that a program with the gradient of a correlated energy writes: their part
// of the input and the files (docs/design/mp2-gradients.md, "Input" and "Output";
// docs/design/cc-gradients.md, "mahoqc-cc-gradient"). Included after correlated_report.hpp and
// staged_files.hpp in the application namespace of the program.
#pragma once

// The names of `density.write` in the order in which the files get their final names.
enum class MatrixFile : std::size_t {
    unrelaxed_mo,
    relaxed_mo,
    relaxed_ao,
    energy_weighted_ao,
    two_particle_unrelaxed,
    two_particle_relaxed
};
constexpr std::array<std::string_view, 6> matrix_file_names{
    "unrelaxed_mo",           "relaxed_mo",          "relaxed_ao", "energy_weighted_ao",
    "two_particle_unrelaxed", "two_particle_relaxed"};
constexpr bool needs_order_two(std::size_t file) {
    return file >= static_cast<std::size_t>(MatrixFile::two_particle_unrelaxed);
}

struct DensityRequest {
    Index max_order = 1;
    std::array<bool, matrix_file_names.size()> files{};
    bool writes(MatrixFile file) const { return files[static_cast<std::size_t>(file)]; }
};

// The object `density` at `location` with its defaults, for the echo.
inline JsonValue read_density(JsonValue echo, const std::string& location,
                              DensityRequest& request) {
    require_kind(echo, JsonKind::object, location);
    require_known_keys(echo, {"max_order", "write"}, location);
    const std::string order = io::member_location(location, "max_order"),
                      written = io::member_location(location, "write");
    if (!echo.find("max_order"))
        echo.add("max_order", JsonValue::integer(1));
    request.max_order = read_integer(*echo.find("max_order"), order);
    if (request.max_order != 1 && request.max_order != 2)
        throw_invalid_input(order, "Expected 1 or 2");
    if (!echo.find("write"))
        echo.add("write", JsonValue::array());
    const JsonValue& write = *echo.find("write");
    require_kind(write, JsonKind::array, written);
    for (std::size_t i = 0; i < write.elements().size(); ++i) {
        const std::string element = io::element_location(written, i);
        const std::string& name = read_string(write.elements()[i], element);
        const auto at = std::find(matrix_file_names.begin(), matrix_file_names.end(), name);
        if (at == matrix_file_names.end())
            throw_invalid_input(element, "Unknown name of a density file");
        const std::size_t file = static_cast<std::size_t>(at - matrix_file_names.begin());
        if (request.files[file])
            throw_invalid_input(element, "Repeated name of a density file");
        if (needs_order_two(file) && request.max_order != 2)
            throw_invalid_input(element, "A matrix of order two needs max_order 2");
        request.files[file] = true;
    }
    return echo;
}

// The density files. Those of order two are staged when their checks have passed, before the
// others, and get their final names after them. `method` is the part of the names of the quantities
// that tells the energy: mp2_rdm1_relaxed, density_mp2_relaxed_total.
template <mahoqc::RealScalar R> class DensityFiles {
  public:
    DensityFiles(const DensityRequest& request, const io::OutputOptions& output, std::string method)
        : request_(request), output_(output), method_(std::move(method)) {}

    void stage_order_two(posthf::DensityKind kind, const rdm::DensityMatrix<R>& density) {
        const bool relaxed = kind == posthf::DensityKind::relaxed;
        const auto file =
            relaxed ? MatrixFile::two_particle_relaxed : MatrixFile::two_particle_unrelaxed;
        if (request_.writes(file))
            keep(file,
                 packed(two_, density, method_ + (relaxed ? "_rdm2_relaxed" : "_rdm2_unrelaxed")));
    }

    // `unrelaxed` is D(0) over all orbitals of `reference`.
    void stage_order_one(const app::CorrelatedPoint<R>& point,
                         const posthf::SpinReference<R>& reference,
                         const std::vector<mahoqc::linalg::Matrix<R>>& unrelaxed,
                         const mahoqc::response_gradient::RelaxedDensities<R>& response) {
        if (request_.writes(MatrixFile::unrelaxed_mo) || request_.writes(MatrixFile::relaxed_mo)) {
            const posthf::EnergyDensityMatrices<R> matrices(reference, point.gradient.integrals,
                                                            point.reduction);
            if (request_.writes(MatrixFile::unrelaxed_mo))
                keep(MatrixFile::unrelaxed_mo,
                     packed(one_, matrices.density_one(unrelaxed), method_ + "_rdm1_unrelaxed"));
            if (request_.writes(MatrixFile::relaxed_mo))
                keep(MatrixFile::relaxed_mo, packed(one_, matrices.density_one(response.relaxed),
                                                    method_ + "_rdm1_relaxed"));
        }
        if (request_.writes(MatrixFile::relaxed_ao)) {
            // C n C^T with the coefficients that the output has, as for the files over orbitals;
            // the density of the SCF was formed before the last turn inside the occupied space.
            const auto& relaxed = response.relaxed_ao;
            const auto& scf = point.gradient.result;
            const auto spin = [&](std::size_t s) {
                const auto& c = s == 1 && scf.unrestricted ? scf.unrestricted->coefficients_beta
                                                           : scf.coefficients;
                return with_determinant(relaxed[s], c, s == 0 ? scf.n_alpha : scf.n_beta,
                                        response.spin_summed ? R(2) : R(1));
            };
            const std::string relaxed_name = "density_" + method_ + "_relaxed_";
            auto record = JsonValue::object();
            if (response.spin_summed) {
                record.add("total", matrix(spin(0), relaxed_name + "total", dimensionless));
            } else {
                const auto alpha = spin(0), beta = spin(1);
                auto total = alpha.clone();
                for (Index q = 0; q < total.columns(); ++q)
                    for (Index p = 0; p < total.rows(); ++p)
                        total(p, q) += beta(p, q);
                record.add("total", matrix(total, relaxed_name + "total", dimensionless));
                record.add("alpha", matrix(alpha, relaxed_name + "alpha", dimensionless));
                record.add("beta", matrix(beta, relaxed_name + "beta", dimensionless));
            }
            keep(MatrixFile::relaxed_ao, std::move(record));
        }
        // It has the part of the determinant already.
        if (request_.writes(MatrixFile::energy_weighted_ao))
            keep(MatrixFile::energy_weighted_ao,
                 matrix(response.energy_weighted, "density_" + method_ + "_energy_weighted",
                        "hartree"));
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

    const DensityRequest& request_;
    const io::OutputOptions& output_;
    const std::string method_;
    StagedFiles one_, two_;
    std::array<JsonValue, matrix_file_names.size()> descriptions_;
};

// What a program does with each matrix of order two whose checks have passed: its records go to
// `density` and its file, if it is wanted, is staged.
template <mahoqc::RealScalar R>
std::function<void(posthf::DensityKind, const rdm::DensityMatrix<R>&,
                   const posthf::OrderTwoValues<R>&)>
order_two_use(DensityParts& density, DensityFiles<R>& files) {
    density.order_two = JsonValue::object();
    return [&density, &files](posthf::DensityKind kind, const rdm::DensityMatrix<R>& matrix,
                              const posthf::OrderTwoValues<R>& values) {
        auto& record = density.order_two.add(
            kind == posthf::DensityKind::relaxed ? "relaxed" : "unrelaxed", JsonValue::object());
        record.add("energy", hartree(values.energy));
        record.add("target", hartree(values.target));
        record.add("whole_trace", io::quantity(values.whole_trace, dimensionless));
        add_checks(density.checks, density.limits, values.checks);
        files.stage_order_two(kind, matrix);
    };
}

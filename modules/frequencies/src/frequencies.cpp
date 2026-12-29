// FRQ-EQ-001 through FRQ-EQ-005, docs/formulation/gradients/harmonic-frequencies.md.
#include "mahoqc/frequencies/frequencies.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/system/rigid_motion.hpp"
#include <algorithm>

namespace mahoqc::frequencies {
namespace {
[[noreturn]] void fail(const std::string& text) { throw Error(ErrorKind::numerical_failure, text); }
void require(bool condition) {
    if (!condition) {
        throw Error(ErrorKind::internal_error,
                    "Invalid frequencies provider, dimensions or settings");
    }
}
template <class R> R checked(R value) {
    if (!math::is_finite(value)) {
        fail("Nonfinite quantity in harmonic analysis");
    }
    return value;
}
template <class R> void accumulate_max(R& maximum, R value) {
    maximum = std::max(maximum, R(math::abs(checked(value))));
}
template <class R> R symmetrize(Matrix<R>& matrix) {
    R asymmetry(0);
    for (Index j = 0; j < matrix.columns(); ++j) {
        checked(matrix(j, j));
        for (Index i = 0; i < j; ++i) {
            const R upper = matrix(i, j) / R(2), lower = matrix(j, i) / R(2);
            accumulate_max(asymmetry, R(upper - lower));
            matrix(i, j) = matrix(j, i) = checked(R(upper + lower));
        }
    }
    return asymmetry;
}

template <class R>
Matrix<R> product(const Matrix<R>& a, const Matrix<R>& b, bool transpose = false) {
    using linalg::Transpose;
    Matrix<R> out(transpose ? a.columns() : a.rows(), b.columns());
    linalg::multiply(transpose ? Transpose::transpose : Transpose::none, Transpose::none, R(1),
                     a.view(), b.view(), R(0), out.view());
    for (Index i = 0; i < out.rows() * out.columns(); ++i) {
        checked(out.data()[i]);
    }
    return out;
}

template <class R> R defect(const Matrix<R>& hessian, const SymmetryOperations<R>& operations) {
    R maximum(0);
    const Index n = hessian.rows();
    for (const auto& op : operations) {
        require(std::ssize(op.permutation) == n / 3);
        for (Index j = 0; j < n; ++j) {
            const Index b = op.permutation[static_cast<std::size_t>(j / 3)];
            require(b >= 0 && b < n / 3);
            for (Index i = 0; i < n; ++i) {
                const Index a = op.permutation[static_cast<std::size_t>(i / 3)];
                require(a >= 0 && a < n / 3);
                R value(0);
                for (std::size_t d = 0; d < 3; ++d)
                    for (std::size_t e = 0; e < 3; ++e) {
                        value += op.matrix[d][static_cast<std::size_t>(i % 3)] *
                                 hessian(i - i % 3 + static_cast<Index>(d),
                                         j - j % 3 + static_cast<Index>(e)) *
                                 op.matrix[e][static_cast<std::size_t>(j % 3)];
                    }
                accumulate_max(maximum, R(value - hessian(3 * a + i % 3, 3 * b + j % 3)));
            }
        }
    }
    return maximum;
}

template <class R>
bool nonstationary(const Matrix<R>& gradient, const std::vector<std::array<R, 3>>& positions) {
    std::array<R, 3> center{};
    for (const auto& p : positions)
        for (std::size_t d = 0; d < 3; ++d)
            center[d] += p[d] / R(gradient.columns());
    const auto rigid = system::orthonormal_rigid_motion_basis(
        positions, std::vector<R>(positions.size(), R(1)), center);
    auto projected = gradient.clone();
    for (const auto& v : rigid.vectors) {
        R dot(0);
        for (std::size_t a = 0; a < v.size(); ++a)
            for (std::size_t d = 0; d < 3; ++d)
                dot += gradient.data()[3 * a + d] * v[a][d];
        for (std::size_t a = 0; a < v.size(); ++a)
            for (std::size_t d = 0; d < 3; ++d)
                projected.data()[3 * a + d] -= dot * v[a][d];
    }
    R largest(0);
    for (Index i = 0; i < 3 * gradient.columns(); ++i)
        accumulate_max(largest, projected.data()[i]);
    return largest > R(16) * math::sqrt(scalar_traits<R>::epsilon());
}

// The test of both gates (tests/test_gates.cpp) compiles this file with an observer in this place.
#if !defined(MAHOQC_OBSERVE_PAIR)
#define MAHOQC_OBSERVE_PAIR(k, slope, curvature)
#endif

// J1: these two tests always use both signs and the reference energy.
template <class R>
void check_pair(Hessian<R>& out, const Evaluation<R>& plus, const Evaluation<R>& minus, Index k,
                R h, R noise) {
    const R g = out.reference.gradient.data()[k];
    const R dp = plus.energy - out.reference.energy, dm = minus.energy - out.reference.energy;
    const R t = math::abs(R((plus.gradient.data()[k] - g) + (minus.gradient.data()[k] - g)));
    const R h2 = h * h;
    const R slope_gate = checked(R(h * t / R(2) + R(4) * (out.energy_resolution + h * noise)));
    const R curvature_gate =
        checked(R(R(16) * out.energy_resolution + R(4) * h * noise + h2 * h2));
    const R slope = checked(R(math::abs(R(dp - dm - R(2) * h * g)) / slope_gate));
    const R curvature = checked(R(math::abs(R(dp + dm - h2 * out.matrix(k, k))) / curvature_gate));
    MAHOQC_OBSERVE_PAIR(k, slope, curvature);
    if (slope > R(1) || curvature > R(1)) {
        fail("Coordinate " + std::to_string(k) + " (+h, -h): failed consistency check: " +
             (slope > R(1) ? "slope" : "curvature") + " (ratio " +
             format_decimal(slope > R(1) ? slope : curvature) + ")");
    }
    out.max_slope_ratio = std::max(out.max_slope_ratio, slope);
    out.max_curvature_ratio = std::max(out.max_curvature_ratio, curvature);
}
} // namespace

template <RealScalar R>
Hessian<R> finite_difference_hessian(const Provider<R>& provider, R h,
                                     const SymmetryOperations<R>& operations) {
    const auto& nuclei = provider.molecule.nuclei();
    const Index atoms = std::ssize(nuclei), n = 3 * atoms;
    require(atoms > 0 && provider.evaluate && checked(h) > R(0) &&
            checked(provider.gradient_noise) >= R(0));
    Matrix<R> geometry(3, atoms);
    std::vector<std::array<R, 3>> positions;
    for (const auto& atom : nuclei)
        positions.push_back(atom.position);
    for (Index i = 0; i < n; ++i)
        geometry.data()[i] =
            positions[static_cast<std::size_t>(i / 3)][static_cast<std::size_t>(i % 3)];
    Hessian<R> out;
    Index number = 0;
    const auto evaluate = [&](const std::string& role) -> Evaluation<R> {
        ++number;
        try {
            for (Index a = 0; a < atoms; ++a)
                for (Index b = 0; b < a; ++b) {
                    if (geometry(0, a) == geometry(0, b) && geometry(1, a) == geometry(1, b) &&
                        geometry(2, a) == geometry(2, b))
                        fail("Nuclei coincide after displacement");
                }
            auto point =
                provider.evaluate(geometry, number == 1 ? std::nullopt : std::optional<Index>{1});
            require(point.gradient.rows() == 3 && point.gradient.columns() == atoms &&
                    point.inner_iterations >= 0);
            checked(point.energy);
            require(checked(point.energy_scale) >= R(0));
            for (Index i = 0; i < n; ++i)
                checked(point.gradient.data()[i]);
            if (number > 1) {
                out.total_iterations += point.inner_iterations;
                if (point.continuity) {
                    if (checked(*point.continuity) < R(1) / math::sqrt(R(2)))
                        fail("Failed consistency check: branch overlap");
                    if (!out.min_branch_overlap || *point.continuity < *out.min_branch_overlap)
                        out.min_branch_overlap = point.continuity;
                }
            }
            for (const auto& warning : point.warnings)
                if (std::find(out.warnings.begin(), out.warnings.end(), warning) ==
                    out.warnings.end())
                    out.warnings.push_back(warning);
            return point;
        } catch (const Error& error) {
            throw Error(error.kind(),
                        "Evaluation " + std::to_string(number) + " (" + role + "): " + error.what(),
                        error.location());
        }
    };
    out.reference = evaluate("reference");
    out.energy_resolution = checked(
        R(R(16) * scalar_traits<R>::epsilon() * std::max(R(1), out.reference.energy_scale)));
    out.matrix = Matrix<R>(n, n);
    for (Index k = 0; k < n; ++k) {
        const R center = geometry.data()[k];
        const std::string coordinate = "coordinate " + std::to_string(k);
        // Screen relative stencil distortion at the default FRQ-EQ-106 error scale.
        const R xp = center + h, xm = center - h;
        const R limit = h * math::sqrt(scalar_traits<R>::epsilon());
        auto resolve = [&](const R& endpoint, const R& length, const char* sign) {
            if (!math::is_finite(endpoint) || !math::is_finite(length) || length <= R(0) ||
                math::abs(R(length - h)) > limit)
                fail("Unresolved displacement at " + coordinate + sign +
                     ": insufficient coordinate precision for step; recenter or use higher precision");
        };
        resolve(xp, R(xp - center), " +h");
        resolve(xm, R(center - xm), " -h");
        geometry.data()[k] = xp;
        const Evaluation<R> plus = evaluate(coordinate + " +h");
        geometry.data()[k] = xm;
        const Evaluation<R> minus = evaluate(coordinate + " -h");
        geometry.data()[k] = center;
        for (Index j = 0; j < n; ++j)
            out.matrix(j, k) =
                checked(R((plus.gradient.data()[j] - minus.gradient.data()[j]) / (R(2) * h)));
        check_pair(out, plus, minus, k, h, provider.gradient_noise);
    }
    out.asymmetry = symmetrize(out.matrix);
    if (!operations.empty())
        out.symmetry_defect = defect(out.matrix, operations);
    if (nonstationary(out.reference.gradient, positions))
        out.warnings.push_back("Frequencies at a non-stationary geometry");
    return out;
}

template <RealScalar R>
Spectrum<R> harmonic_analysis(const Matrix<R>& hessian, const std::vector<R>& masses,
                              const std::vector<std::array<R, 3>>& positions) {
    const Index n = hessian.rows();
    require(n > 0 && n == hessian.columns() && n == 3 * std::ssize(masses) &&
            masses.size() == positions.size());
    std::array<R, 3> center{};
    R total(0);
    std::vector<R> weights;
    for (const R& mass : masses) {
        require(checked(mass) > R(0));
        total += mass;
        weights.push_back(math::sqrt(mass));
    }
    checked(total);
    for (std::size_t a = 0; a < masses.size(); ++a)
        for (std::size_t d = 0; d < 3; ++d)
            center[d] += (masses[a] / total) * positions[a][d];
    const auto rigid = system::orthonormal_rigid_motion_basis(positions, weights, center);
    Spectrum<R> result;
    result.external_count = static_cast<Index>(rigid.count);
    if ((n == 3 && rigid.count != 3) || (n > 3 && rigid.count < 5))
        fail("Unresolved rigid-motion rank");
    const Index modes = n - result.external_count;
    Matrix<R> mw(n, n), external(n, n);
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < n; ++i) {
            const std::size_t a = static_cast<std::size_t>(i / 3), b = static_cast<std::size_t>(j / 3);
            mw(i, j) = checked(R(hessian(i, j) / (weights[a] * weights[b])));
            R entry(0);
            for (const auto& v : rigid.vectors)
                entry +=
                    v[a][static_cast<std::size_t>(i % 3)] * v[b][static_cast<std::size_t>(j % 3)];
            external(i, j) = checked(entry);
        }
    const auto right = product(mw, external), block = product(external, right);
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < n; ++i) {
            accumulate_max(result.curvature, block(i, j));
            accumulate_max(result.coupling, R(right(i, j) - block(i, j)));
            external(i, j) = R(i == j ? 1 : 0) - external(i, j);
        }
    if (!modes) {
        result.modes = Matrix<R>(n, 0);
        return result;
    }
    // FRQ-EQ-004: the last columns span the unit eigenspace of I-P_ext.
    linalg::Vector<R> values(n);
    linalg::symmetric_eigen(external.view(), values.view());
    Matrix<R> basis(n, modes);
    for (Index j = 0; j < modes; ++j)
        for (Index i = 0; i < n; ++i)
            basis(i, j) = external(i, j + result.external_count);
    auto reduced = product(basis, product(mw, basis), true);
    symmetrize(reduced);
    linalg::Vector<R> theta(modes);
    linalg::symmetric_eigen(reduced.view(), theta.view());
    result.modes = product(basis, reduced);
    const R factor = constants::UnitConversion<R>::hartree_to_reciprocal_centimetre();
    for (Index j = 0; j < modes; ++j) {
        R energy = math::sqrt(R(math::abs(checked(theta(j)))));
        if (theta(j) < R(0)) {
            ++result.imaginary_count;
            energy = -energy;
        }
        result.energies.push_back(energy);
        result.wavenumbers.push_back(checked(R(factor * energy)));
    }
    return result;
}
#define INSTANTIATE(R)                                                                             \
    template Hessian<R> finite_difference_hessian(const Provider<R>&, R,                           \
                                                  const SymmetryOperations<R>&);                   \
    template Spectrum<R> harmonic_analysis(const Matrix<R>&, const std::vector<R>&,                \
                                           const std::vector<std::array<R, 3>>&)
INSTANTIATE(std::type_identity_t<Binary32>);
INSTANTIATE(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
INSTANTIATE(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
INSTANTIATE(std::type_identity_t<MultiPrecision>);
#endif
#undef INSTANTIATE
} // namespace mahoqc::frequencies

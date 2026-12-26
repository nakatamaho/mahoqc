#ifndef MAHOQC_CI_REFERENCE_HPP
#define MAHOQC_CI_REFERENCE_HPP

#include "mahoqc/ci/orbitals.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>

namespace mahoqc::ci::detail {

inline void consistent(bool condition) {
    if (!condition)
        throw Error(ErrorKind::internal_error,
                    "ci: inconsistent restricted reference or orbital mapping");
}

template <RealScalar R> void finite(const R& x, const char* name) {
    if (!math::is_finite(x))
        throw Error(ErrorKind::numerical_failure, std::string("ci: nonfinite ") + name);
}

template <RealScalar R> R allowance(Index n) {
    const R q = math::from_integer<R>(n) * scalar_traits<R>::epsilon();
    if (q >= 1 || 32 * q / (1 - q) >= R(1) / 4)
        throw Error(ErrorKind::numerical_failure,
                    "ci: vacuous metric gate at dimension " + std::to_string(n));
    return 32 * q / (1 - q);
}

template <RealScalar R>
linalg::Matrix<R> project(const linalg::Matrix<R>& c, linalg::ConstMatrixView<R> op) {
    using enum linalg::Transpose;
    linalg::Matrix<R> work(c.rows(), c.columns()), mo(c.columns(), c.columns());
    linalg::multiply(none, none, R(1), op, c, R(0), work);
    linalg::multiply(transpose, none, R(1), c, work, R(0), mo);
    return mo;
}

// Scaled Frobenius norm of the MO matrix minus its target diagonal.
template <RealScalar R>
R defect(linalg::Matrix<R> mo, const linalg::Vector<R>* energies = nullptr) {
    R scale(0);
    for (Index j = 0; j < mo.columns(); ++j) {
        mo(j, j) -= energies ? (*energies)(j) : R(1);
        for (Index i = 0; i < mo.rows(); ++i) {
            finite(mo(i, j), "MO defect");
            scale = math::max(scale, math::abs(mo(i, j)));
        }
    }
    if (scale == 0)
        return scale;
    R sum(0);
    for (Index j = 0; j < mo.columns(); ++j)
        for (Index i = 0; i < mo.rows(); ++i) {
            const R x = mo(i, j) / scale;
            sum += x * x;
        }
    const R norm = scale * math::sqrt(sum);
    finite(norm, "MO defect norm");
    return norm;
}

template <RealScalar R>
linalg::Matrix<R> canonical_fock(const scf::ScfProblem<R>& p, const scf::ScfResult<R>& s,
                                 bool compensated) {
    const auto& c = s.coefficients;
    if (!s.restricted_open) {
        auto half = s.density.clone();
        for (Index j = 0; j < half.columns(); ++j)
            for (Index i = 0; i < half.rows(); ++i) {
                half(i, j) /= R(2);
                if (half(i, j) == 0 && s.density(i, j) != 0)
                    throw Error(ErrorKind::numerical_failure, "ci: RHF density range loss");
            }
        const auto f = scf::spin_fock<R>(p, scf::Method::rhf, half, half, compensated);
        return project<R>(c, f.alpha);
    }
    const auto& open = s.restricted_open.value();
    const auto f =
        scf::spin_fock<R>(p, scf::Method::rohf, open.density_alpha, open.density_beta, compensated);
    auto a = project<R>(c, f.alpha);
    const auto b = project<R>(c, f.beta);
    // ROH-EQ-001/002 in the common MO frame: B = F_beta - F_alpha,
    // W has diagonal entries occupation / 2.
    const auto occupation = [&](Index i) -> int { return int(i < p.n_beta) + int(i < p.n_alpha); };
    for (Index j = 0; j < c.columns(); ++j)
        for (Index i = 0; i < c.columns(); ++i) {
            const R exchange = b(i, j) - a(i, j);
            a(i, j) = (a(i, j) + b(i, j) + R(occupation(i) + occupation(j) - 2) * exchange) / 2;
        }
    return a;
}

template <RealScalar R>
void check_reference(const scf::ScfProblem<R>& p, const scf::ScfOptions<R>& o,
                     const scf::ScfResult<R>& s, const ReferenceSymmetry<R>* sym,
                     OrbitalPartition<R>& out) {
    if ((o.method != scf::Method::rhf && o.method != scf::Method::rohf) || s.unrestricted)
        throw Error(ErrorKind::unsupported, "CI requires RHF or ROHF orbitals", "method.name");
    const Index k = p.overlap.rows(), n = s.coefficients.columns();
    consistent(n > 0 && n <= k && s.coefficients.rows() == k && s.orbital_energies.size() == n &&
               bool(s.restricted_open) == (o.method == scf::Method::rohf) &&
               (s.restricted_open || p.n_alpha == p.n_beta) && s.n_alpha == p.n_alpha &&
               s.n_beta == p.n_beta && p.n_beta >= 0 && p.n_beta <= p.n_alpha && p.n_alpha <= n &&
               s.overlap_eigenvalues.size() == k && s.cutoff == o.overlap_eigenvalue &&
               s.nuclear_repulsion == p.nuclear_repulsion && bool(o.prepare) == bool(sym) &&
               std::ssize(s.labels[0]) == (sym ? n : 0) && s.labels[1].empty() &&
               s.history.size() >= 2 && std::ssize(s.history) <= o.max_iterations);
    if (sym)
        consistent(sym->overlap.data() == p.overlap.data() && sym->adapted.frame.rows() == k &&
                   sym->adapted.frame.columns() == n);
    Index square{}, size{};
    if (__builtin_mul_overflow(k, k, &square) || __builtin_mul_overflow(square, square, &size))
        throw Error(ErrorKind::unsupported, "ci: AO integral size is not representable");
    consistent(p.eri_shape == std::array<Index, 4>{k, k, k, k} && std::ssize(p.eri) == size);
    for (const auto& x : p.eri)
        finite(x, "AO repulsion");
    auto matrix = [k](linalg::ConstMatrixView<R> m) {
        consistent(m.rows() == k && m.columns() == k);
        for (Index j = 0; j < k; ++j)
            for (Index i = 0; i < k; ++i)
                finite(m(i, j), "reference matrix");
    };
    matrix(p.overlap);
    matrix(p.kinetic);
    matrix(p.attraction);
    matrix(s.density);
    if (s.restricted_open) {
        matrix(s.restricted_open->density_alpha);
        matrix(s.restricted_open->density_beta);
        finite(s.restricted_open->spin_squared, "reference spin");
    }
    for (Index i = 0; i < k; ++i)
        finite(s.overlap_eigenvalues(i), "overlap eigenvalue");
    for (const auto& x : {s.one_electron, s.two_electron, s.nuclear_repulsion, s.cutoff,
                          o.energy_change, o.orbital_gradient})
        finite(x, "reference scalar");
    Index step = 0;
    for (const auto& row : s.history) {
        ++step;
        finite(row.total_energy, "history energy");
        finite(row.max_residual, "history residual");
        consistent(row.iteration == step && bool(row.energy_change) == (step > 1) &&
                   row.max_residual >= 0);
        if (row.energy_change)
            finite(*row.energy_change, "history change");
    }
    const auto& last = s.history.back();
    consistent(last.total_energy == s.total && o.energy_change > 0 && o.orbital_gradient > 0);
    const auto defaults = scf::default_options<R>();
    auto achieved = [](const char* name, const R& value, const R& limit) {
        if (value >= limit)
            throw Error(ErrorKind::numerical_failure,
                        std::string("ci: achieved ") + name + "=" + format_decimal(value) +
                            " must be below " + format_decimal(limit));
    };
    achieved("energy change", math::abs(*last.energy_change),
             std::min(o.energy_change, defaults.energy_change));
    achieved("orbital gradient", last.max_residual,
             std::min(o.orbital_gradient, defaults.orbital_gradient));
    const auto limit = scf::metric_limit<R>(s);
    if (!limit)
        throw Error(ErrorKind::numerical_failure,
                    "ci: the overlap spectrum gives no metric limit in this scalar type");
    out.metric = *limit;
    const auto image = linalg::multiply_accurate<R>(p.overlap, s.coefficients);
    const auto found = linalg::gram_defect<R>(s.coefficients, image);
    if (!found)
        throw Error(ErrorKind::numerical_failure, "ci: nonfinite MO defect");
    const R metric = *found;
    if (metric > out.metric)
        throw Error(ErrorKind::numerical_failure, "ci: metric defect=" + format_decimal(metric) +
                                                      " exceeds " + format_decimal(out.metric));
    R scale(1);
    for (Index i = 0; i < n; ++i) {
        finite(s.orbital_energies(i), "orbital energy");
        scale = math::max(scale, math::abs(s.orbital_energies(i)));
    }
    out.canonical_defect = defect(canonical_fock(p, s, sym != nullptr), &s.orbital_energies);
    out.resolution = R(8) * math::sqrt(scalar_traits<R>::epsilon()) * scale;
    out.gap = math::max<R>(out.resolution, R(4) * out.canonical_defect);
    finite(out.gap, "gap gate");
}
} // namespace mahoqc::ci::detail
#endif

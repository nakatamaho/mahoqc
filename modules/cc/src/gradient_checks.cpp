#include "mahoqc/cc/gradient_checks.hpp"

#include "connected.hpp"
#include "solver.hpp"
#include "triples_kernel.hpp"

#include "mahoqc/cc/residual.hpp"

#include <type_traits>

namespace mahoqc::cc {
namespace {

using detail::kernel::CompensatedReal, detail::kernel::spins;

template <RealScalar Real> std::span<const Real> spans(const linalg::Matrix<Real>& m) {
    return {m.data(), static_cast<std::size_t>(m.rows() * m.columns())};
}

// action(term) for the terms of <x, y>, CCG-EQ-001, each unique amplitude once.
template <RealScalar Real, typename Action>
void each_term(const Amplitudes<Real>& x, const Amplitudes<Real>& y, Action&& action) {
    const bool closed = x.closed_shell();
    for (const Spin s : spins) {
        if (closed && s == Spin::beta) {
            continue;
        }
        const auto one = spans(x.singles(s)), two = spans(y.singles(s));
        for (std::size_t k = 0; k < one.size(); ++k) {
            action(Real(one[k] * two[k]) * Real(closed ? 2 : 1));
        }
    }
    for (const auto& [s, u] : detail::kernel::held_pairs) {
        if (closed && s == u) {
            continue;
        }
        const auto &one = x.doubles(s, u), &two = y.doubles(s, u);
        const std::array<Index, 4> size{one.dimension(0), one.dimension(1), one.dimension(2),
                                        one.dimension(3)};
        const bool like = s == u;
        detail::kernel::for_each(size, [&](Index a, Index b, Index i, Index j) {
            if (like && (a >= b || i >= j)) {
                return;
            }
            action(
                Real(one(a, b, i, j) * (closed ? Real(Real(2) * two(a, b, i, j) - two(b, a, i, j))
                                               : two(a, b, i, j))));
        });
    }
}

} // namespace

template <RealScalar Real>
void check_gradient_denominators(const ReferenceSpace<Real>& space, GradientModel model) {
    detail::triples_kernel::check_space(space, space.spin(Spin::alpha).occupied.rows());
    if (space.closed_shell) {
        detail::check_denominators(detail::ClosedShell<Real>(space), space.gap_limit);
    } else {
        detail::check_denominators(detail::SpinBlocks<Real>(space), space.gap_limit);
    }
    if (model == GradientModel::ccsd_t) {
        detail::triples_kernel::check_triples_denominators(space);
    }
    detail::finite(space.reference_energy, "reference energy");
}

template <RealScalar Real>
ResidualTerm<Real> residual_term(const ReferenceSpace<Real>& space,
                                 const ContractionBackend<Real>& backend, const Amplitudes<Real>& t,
                                 const Amplitudes<Real>& lambda) {
    detail::validate(space, backend.basis_size(), t);
    detail::validate(space, backend.basis_size(), lambda);
    if (!detail::has_excitation(t)) {
        return {};
    }
    const Amplitudes<Real> omega = residual(space, backend, t).omega;
    const auto norm = [&](const auto& form) -> Real {
        return detail::norm<Real>(form, [&](const detail::Position& p) -> const Real& {
            return detail::element(omega, p);
        });
    };
    ResidualTerm<Real> r;
    r.residual = space.closed_shell ? norm(detail::ClosedShell<Real>(space))
                                    : norm(detail::SpinBlocks<Real>(space));
    CompensatedReal<Real> sum, sizes;
    each_term(lambda, omega, [&](const Real& term) {
        sum.add(term);
        sizes.add(math::abs(term));
    });
    r.energy = sum.value;
    r.magnitude = sizes.value;
    detail::finite(r.energy, "product of multipliers and residual");
    detail::finite(r.magnitude, "product of multipliers and residual");
    return r;
}

template <RealScalar Real> Real sum_of_magnitudes(const Amplitudes<Real>& t) {
    const bool closed = t.closed_shell();
    const Real both(closed ? 2 : 1); // spins of a closed shell
    CompensatedReal<Real> sum;
    for (const Spin s : spins) {
        for (const Real& x : spans(t.singles(s))) {
            sum.add(math::abs(x));
        }
    }
    for (const auto& [s, u] : detail::kernel::held_pairs) {
        const auto& x = closed ? t.doubles(Spin::alpha, Spin::beta) : t.doubles(s, u);
        if (closed && s == u && s == Spin::beta) {
            continue; // with alpha
        }
        const bool like = s == u;
        detail::kernel::for_each(
            {x.dimension(0), x.dimension(1), x.dimension(2), x.dimension(3)},
            [&](Index a, Index b, Index i, Index j) {
                if (!like) {
                    sum.add(math::abs(x(a, b, i, j)));
                } else if (a < b && i < j) {
                    const Real value = closed ? Real(x(a, b, i, j) - x(b, a, i, j)) : x(a, b, i, j);
                    sum.add(Real(both * math::abs(value)));
                }
            });
    }
    return sum.value;
}

template <RealScalar Real>
std::vector<posthf::Mp2DensityCheck<Real>> check_order_one(
    const posthf::SpinReference<Real>& reference, const posthf::Mp2DensityMatrices<Real>& matrices,
    posthf::Mp2Matrices kind, std::span<const linalg::Matrix<Real>> density,
    std::span<const linalg::Matrix<Real>> theta, const GradientEnergies<Real>& energies) {
    std::vector<posthf::Mp2DensityCheck<Real>> out = matrices.check_trace(kind, density);
    const auto fits = [](bool ok) {
        detail::require(ok, "cc gradient checks: matrices of another reference");
    };
    fits(theta.size() == reference.spins.size());
    // Over a column, the columns, the spins: no sum has more than n terms at a time.
    Real trace(0), sizes(0);
    Index functions = 0;
    for (std::size_t s = 0; s < theta.size(); ++s) {
        const auto& c = reference.spins[s].coefficients;
        functions = c.rows();
        fits(theta[s].rows() == c.rows() && theta[s].columns() == c.columns());
        Real spin(0), spin_size(0);
        for (Index p = 0; p < c.columns(); ++p) {
            Real column(0), column_size(0);
            for (Index mu = 0; mu < c.rows(); ++mu) {
                const Real term = c(mu, p) * theta[s](mu, p);
                column += term;
                column_size += math::abs(term);
            }
            spin += column;
            spin_size += column_size;
        }
        trace += spin;
        sizes += spin_size;
    }
    const auto fock = matrices.fock_sum(density);
    const bool relaxed = kind == posthf::Mp2Matrices::relaxed;
    const Real unit =
        Real(64) * math::from_integer<Real>(functions) * scalar_traits<Real>::epsilon();
    posthf::Mp2DensityCheck<Real> record;
    record.check = "energy_one";
    record.matrix = relaxed ? "relaxed" : "unrelaxed";
    Real defect = fock.value + trace / Real(4) - energies.correlation - energies.amplitudes;
    if (relaxed) {
        defect -= energies.orbitals;
    }
    record.value = math::abs(defect);
    record.limit = fock.limit + unit * sizes / Real(4) +
                   matrices.integral_error() * (Real(1) + energies.t_sizes) *
                       (energies.t_sizes + energies.lambda_sizes);
    out.push_back(record);
    return out;
}

#define MAHOQC_CC_GRADIENT_CHECKS(Real)                                                            \
    template void check_gradient_denominators(const ReferenceSpace<Real>&, GradientModel);         \
    template ResidualTerm<Real> residual_term(const ReferenceSpace<Real>&,                         \
                                              const ContractionBackend<Real>&,                     \
                                              const Amplitudes<Real>&, const Amplitudes<Real>&);   \
    template Real sum_of_magnitudes(const Amplitudes<Real>&);                                      \
    template std::vector<posthf::Mp2DensityCheck<Real>> check_order_one(                           \
        const posthf::SpinReference<Real>&, const posthf::Mp2DensityMatrices<Real>&,               \
        posthf::Mp2Matrices, std::span<const linalg::Matrix<Real>>,                                \
        std::span<const linalg::Matrix<Real>>, const GradientEnergies<Real>&);

MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<Binary32>)
MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc

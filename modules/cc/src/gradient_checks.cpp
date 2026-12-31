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

#define MAHOQC_CC_GRADIENT_CHECKS(Real)                                                            \
    template void check_gradient_denominators(const ReferenceSpace<Real>&, GradientModel);         \
    template ResidualTerm<Real> residual_term(const ReferenceSpace<Real>&,                         \
                                              const ContractionBackend<Real>&,                     \
                                              const Amplitudes<Real>&, const Amplitudes<Real>&);   \
    template Real sum_of_magnitudes(const Amplitudes<Real>&);

MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<Binary32>)
MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_GRADIENT_CHECKS(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc

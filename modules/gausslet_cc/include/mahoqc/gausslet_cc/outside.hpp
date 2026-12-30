#pragma once
#include "mahoqc/gausslet_cc/singles.hpp"
#include "mahoqc/gausslet_mp2/remainder.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"

#include <algorithm>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

// CCSD energy of the whole basis: that of the active space, the second-order remainder times the
// ratio of two steps, and the singles outside, GCL-EQ-008 to GCL-EQ-010,
// docs/design/gausslet-cc.md. Energies in hartree.

namespace mahoqc::gausslet_cc {

// Vectors that give the lengths of both steps.
inline constexpr Index ratio_length_vectors = 8;

// Traces of one vector for the residual of CCSD and for that of the second-order energy,
// GMP-EQ-009.
template <RealScalar Real> struct RatioSample {
    gausslet_mp2::StepSample<Real> coupled, second;
};

template <RealScalar Real> struct StepRatio {
    Real theta, theta_second;       // lengths for both residuals
    Real value, deviation;          // f and sigma_f, GCL-EQ-009
    Real lowering, lowering_second; // means of q and q'
    InsideCheck<Real> inside;       // of the first vector for the lengths
    std::vector<RatioSample<Real>> lengths, samples;
};

struct RatioRequest {
    std::uint64_t seed;
    Index vectors; // for the ratio, 2 to 2^24
};

namespace detail {

// Both steps from the same vectors. The step object must belong to the second-order energy in the
// active space of the residual, which is not checked; `coupled_energy` forms both.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
StepRatio<Real> step_ratio(gausslet_mp2::Remainder<Real, Work>& step,
                           WholeResidual<Real, Work>& residual, const RatioRequest& request) {
    using gausslet_mp2::VectorSet;
    gausslet_mp2::detail::require_count(request.vectors);
    const auto kind = ErrorKind::numerical_failure;
    StepRatio<Real> result{Real(0), Real(0), Real(0), Real(0), Real(0), Real(0), {}, {}, {}};
    const auto sample = [&](VectorSet set, Index number) -> RatioSample<Real> {
        const linalg::Vector<Real> z = step.random(request.seed, set, number);
        return {step.traces(step.step_of(z, residual)), step.traces(step.first_step(z))};
    };
    {
        linalg::Matrix<Real> z(residual.singles().rows(), 1);
        const auto signs = step.random(request.seed, VectorSet::ratio_length, 0);
        for (Index k = 0; k < z.rows(); ++k)
            z(k, 0) = signs(k);
        result.inside = residual.check_inside(std::as_const(z).column(0));
    }
    for (Index k = 0; k < ratio_length_vectors; ++k)
        result.lengths.push_back(sample(VectorSet::ratio_length, k));
    const auto length = [&](auto member) -> Real {
        Real a(0), b(0);
        for (const auto& s : result.lengths) {
            b += (s.*member).b;
            a += (s.*member).a;
        }
        detail::require(gausslet_product::detail::positive(a) &&
                            gausslet_product::detail::positive(b),
                        kind, "Length of the step for the ratio is not positive and finite");
        return b / a;
    };
    result.theta = length(&RatioSample<Real>::coupled);
    result.theta_second = length(&RatioSample<Real>::second);

    std::vector<Real> q, second;
    const auto lowering = [](const Real& theta, const gausslet_mp2::StepSample<Real>& s) -> Real {
        return theta * Real(2 * s.b - theta * s.a);
    };
    for (Index k = 0; k < request.vectors; ++k) {
        result.samples.push_back(sample(VectorSet::ratio, k));
        const RatioSample<Real>& s = result.samples.back();
        q.push_back(lowering(result.theta, s.coupled));
        second.push_back(lowering(result.theta_second, s.second));
        result.lowering += q.back();
        result.lowering_second += second.back();
    }
    const Real count = math::from_integer<Real>(request.vectors);
    result.lowering /= count;
    result.lowering_second /= count;
    // Estimated standard deviation of a mean from the squared distances.
    const auto deviation = [&](const Real& squares) -> Real {
        return math::sqrt(Real(squares / Real(count * Real(count - 1))));
    };
    Real scatter(0);
    for (const Real& x : second)
        scatter += Real(x - result.lowering_second) * Real(x - result.lowering_second);
    detail::require(math::is_finite(result.lowering) && math::is_finite(scatter) &&
                        result.lowering_second > 0 &&
                        result.lowering_second >= 5 * deviation(scatter),
                    kind, "Lowering of the second-order energy is lost in its scatter");
    result.value = result.lowering / result.lowering_second;
    detail::require(result.value > 0, kind, "Ratio of the two steps is not positive");
    scatter = Real(0);
    for (std::size_t k = 0; k < q.size(); ++k) {
        const Real x = q[k] - result.value * second[k];
        scatter += x * x;
    }
    result.deviation = deviation(scatter) / result.lowering_second;
    detail::require(math::is_finite(result.deviation), kind,
                    "Ratio of the two steps is not finite");
    return result;
}

} // namespace detail

// Second-order energy of the whole basis with the standard deviation of its mean: zero if the
// energy is exact, because the first space of G5 was the whole empty space.
template <RealScalar Real> struct WholeSecondOrder {
    Real energy, deviation;
};

enum class Outside {
    computed,
    nothing,  // the active space is the whole empty space
    left_out, // no second-order energy of the whole basis, or no vectors for the ratio
};

template <RealScalar Real> struct CoupledEnergy {
    Outside outside;
    Real active;                              // E_act
    Real remainder;                           // E_1^(2) - E^(2)[X]; zero unless computed
    Real doubles, singles;                    // f times the remainder, and Delta E_S
    Real correlation;                         // E_cc, or E_act alone
    Real deviation;                           // sigma_cc
    Real left;                                // Lambda_cc, an estimate and no bound
    bool resolved;                            // the remainder is below -3 sigma_z
    std::optional<StepRatio<Real>> ratio;     // if computed
    std::optional<SinglesEnergy<Real>> outer; // of the singles, if computed
};

// The second-order energy GMP-EQ-005 in the active space and its amplitudes are formed here, from
// the integrals of `space`. The limits of the design for a warning are for the caller: `left` above
// 0.0002 hartree, and `resolved`.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
CoupledEnergy<Real>
coupled_energy(const Reference<Real, Work>& reference, const VirtualSpace<Real, Work>& space,
               const ActiveSolution<Real>& solution,
               const std::optional<WholeSecondOrder<Real>>& whole, const RatioRequest& request) {
    detail::check_overlap(reference, space);
    detail::check_amplitudes(reference, space, solution.ccsd.amplitudes);
    CoupledEnergy<Real> result{Outside::computed,
                               solution.correlation(),
                               Real(0),
                               Real(0),
                               Real(0),
                               Real(0),
                               Real(0),
                               Real(0),
                               true,
                               {},
                               {}};
    result.correlation = result.active;
    if (space.size() == reference.functions() - reference.occupied()) {
        result.outside = Outside::nothing;
        return result;
    }
    if (!whole || request.vectors == 0) {
        result.outside = Outside::left_out;
        return result;
    }
    detail::require(math::is_finite(whole->energy) && math::is_finite(whole->deviation) &&
                        whole->deviation >= 0,
                    ErrorKind::invalid_input, "Invalid second-order energy of the whole basis");
    gausslet_mp2::detail::require_count(request.vectors);
    WholeResidual<Real, Work> residual(reference, space, solution.ccsd.amplitudes, solution.inside);
    result.outer = singles_outside(reference, residual.singles().view(), space.levels(0));
    result.singles = result.outer->energy;
    const gausslet_mp2::SpaceEnergy<Real> second = gausslet_mp2::space_energy(reference, space);
    {
        gausslet_mp2::Remainder<Real, Work> step(reference, space, second);
        result.ratio = detail::step_ratio(step, residual, request);
    }
    const Real f = result.ratio->value;
    result.remainder = whole->energy - second.correlation;
    result.resolved = !(result.remainder > -3 * whole->deviation);
    result.doubles = f * result.remainder;
    result.correlation = Real(result.active + result.doubles) + result.singles;
    const Real own = result.ratio->deviation * result.remainder, given = f * whole->deviation;
    result.deviation = math::sqrt(Real(own * own + given * given));
    result.left = 3 * math::abs(Real(result.doubles + result.singles)) / 50;
    detail::require(math::is_finite(result.correlation) && math::is_finite(result.deviation),
                    ErrorKind::numerical_failure, "Coupled-cluster energy is not finite");
    return result;
}

// Bytes of one `coupled_energy`, at most, beside the reference, the space and the active solution,
// for factors from exported data.
struct CoupledBytes {
    Index vectors;  // of the length N
    Index matrices; // of the space, with the second-order amplitudes
    Index copy;     // of the factors, for the rounding of the singles
    Index step;     // of gausslet_mp2, with the samples of both residuals
    Index total;
};

// Before any allocation of the size of the basis.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
CoupledBytes coupled_bytes(const gausslet_product::ProductPlan<Real, Work>& plan, Index occupied,
                           Index space, Index vectors) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    gausslet_mp2::detail::require_count(vectors);
    detail::require(space > 0, ErrorKind::invalid_input, "Empty active space");
    const Index bytes = stored_bytes<Real>(), n = plan.sizes().functions;
    const Index holes = product({occupied, occupied});
    CoupledBytes result{};
    // zeta; y, the singles and what the preparation holds: F~X, one exchange, one product and the
    // mixed potentials. Afterwards the potentials of one vector or, for the singles, single
    // vectors, some of the preparation type, are fewer or as many.
    const Index work = (stored_bytes<Work>() + bytes - 1) / bytes;
    result.vectors =
        product({n, bytes,
                 sum(product({holes, space}), sum(product({3, sum(space, occupied)}),
                                                  sum(holes, sum(product({6, work}), 16))))});
    result.matrices =
        product({bytes, space,
                 sum(product({sum(4, product({occupied, sum(occupied, 1)}) / 2), space}),
                     sum(gausslet_mp2::detail::block_sites, 16))});
    for (const auto& axis : plan.axes())
        result.matrices = sum(result.matrices, product({bytes, axis.size(), sum(axis.size(), 66)}));
    result.copy = sum(
        sum(plan.sizes().factor_bytes, sum(plan.sizes().pair_bytes, plan.sizes().grouped_bytes)),
        gausslet_scf::detail::copy_bytes<Real, Work>(plan, nullptr));
    // Twice the samples of a step with so many vectors for its mean.
    result.step = product(
        {2, gausslet_mp2::step_sizes(plan, occupied, 0, space, {1, std::max(vectors, Index(2)), 0})
                .samples});
    const auto single = gausslet_mp2::step_sizes(plan, occupied, 0, space, {1, 2, 0});
    result.step = sum(result.step, sum(single.vectors, single.matrices));
    for (const Index part : {result.vectors, result.matrices, result.copy, result.step})
        result.total = sum(result.total, part);
    result.total = sum(result.total, 4096);
    return result;
}

} // namespace mahoqc::gausslet_cc

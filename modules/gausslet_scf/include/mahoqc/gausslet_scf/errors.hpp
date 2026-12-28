#pragma once
#include "mahoqc/gausslet_product/errors.hpp"
#include "mahoqc/gausslet_scf/determinant.hpp"

#include <algorithm>
#include <optional>
#include <utility>

// Estimates for the energy and the residual of one closed-shell determinant, each source
// apart, docs/design/gausslet-rhf.md, "Error fields". The Gaussian sum, the box and the error
// of the diagonal rule have no field: they are properties of the model.

namespace mahoqc::gausslet_scf {

// In hartree. GRH-EQ-107 for orthonormal orbitals, and GRH-EQ-106 for their defect.
template <RealScalar Work> struct ClosedShellErrors {
    Work kinetic;        // elements of T, with the factor of the metric
    Work attraction;     // factors I
    Work metric;         // normalization, and the overlaps across an axis in the kinetic form
    Work interaction;    // factors P
    Work weights;        // the weights, with factors that contain their errors
    Work orthonormality; // effect of the defect of C^T C, with the error of its measurement

    // u_E of GRH-EQ-107: the errors of the arrays, without the defect of the orbitals.
    Work arrays() const {
        return gausslet_product::detail::upper(
            Work(kinetic + attraction + metric + interaction + weights));
    }
};

// Estimates of the rounding. Both are absent if they would not hold,
// docs/design/gausslet-rhf.md#rounding.
template <RealScalar Work> struct ClosedShellRounding {
    std::optional<Work> energy, residual;
};

namespace detail {

// The largest defect of the columns from `first` on, with one another and with those before.
template <RealScalar Work, RealScalar Real>
Work orthonormality_defect(linalg::ConstMatrixView<Real> orbitals, Index first) {
    Work result(0);
    for (Index b = first; b < orbitals.columns(); ++b)
        for (Index a = 0; a <= b; ++a) {
            CompensatedSum<Work> sum(orbitals.rows(), Work(a == b ? -1 : 0));
            for (Index i = 0; i < orbitals.rows(); ++i)
                sum.add(math::convert<Work>(orbitals(i, a)), math::convert<Work>(orbitals(i, b)));
            const Work most = math::abs(sum.value()) + sum.error();
            require(math::is_finite(most), ErrorKind::numerical_failure,
                    "Defect of the orbitals is not finite");
            result = math::max(result, most);
        }
    return result;
}

} // namespace detail

// Upper value of the largest element of |C^T C - 1|: measured in the preparation type, plus the
// error of the measurement.
template <RealScalar Work, RealScalar Real>
    requires Preparation<Work, Real>
Work orthonormality_defect(linalg::ConstMatrixView<Real> orbitals) {
    detail::check_orbitals(orbitals.rows(), orbitals);
    return detail::orthonormality_defect<Work>(orbitals, Index(0));
}

namespace detail {

// |c_a| o |c_b|; a product that is not zero does not vanish.
template <RealScalar Real>
void add_charges(linalg::ConstVectorView<Real> x, linalg::ConstVectorView<Real> y,
                 linalg::Vector<Real>& result) {
    for (Index i = 0; i < x.size(); ++i)
        result(i) += gausslet_product::detail::times(math::abs(x(i)), math::abs(y(i)));
}

// Sum of the magnitudes of the eigenvalues of the symmetric part.
template <RealScalar Work, RealScalar Real> Work trace_norm(const linalg::Matrix<Real>& epsilon) {
    const Index n = epsilon.rows();
    linalg::Matrix<Work> matrix(n, n);
    linalg::Vector<Work> values(n);
    for (Index b = 0; b < n; ++b)
        for (Index a = 0; a < n; ++a)
            matrix(a, b) =
                (math::convert<Work>(epsilon(a, b)) + math::convert<Work>(epsilon(b, a))) / 2;
    linalg::symmetric_eigen(matrix.view(), values.view());
    Work sum(0);
    for (Index a = 0; a < n; ++a)
        sum += math::abs(values(a));
    return sum;
}

// The range of all estimates here: `upper` covers sums over all elements of the orbitals and
// over all pairs of orbitals.
inline void check_range(Index functions, Index occupied) {
    gausslet_product::detail::check_summands(
        gausslet_product::detail::product({functions, occupied}));
}

// 1 + 2 (n + 1) eps, eps the unit roundoff, for the rounding of absolute charges on both sides of a
// form. Each side is too small by n factors 1 - eps at most, and (1 - eps)^(-2n) stays below for
// 2 n (n + 1) eps <= 1.
template <RealScalar Real, RealScalar Work> Work charge_inflation(Index occupied) {
    const Work epsilon = math::convert<Work>(scalar_traits<Real>::epsilon());
    const Index pairs = gausslet_product::detail::product({occupied, occupied + 1});
    require(pairs < Index(1) << 40 && math::from_integer<Work>(pairs) * epsilon <= 1,
            ErrorKind::unsupported, "Too many orbitals for an error estimate");
    return 1 + math::from_integer<Work>(occupied + 1) * epsilon;
}

// Roundings on one path to the energy, and to an element of F_C c_a,
// docs/design/gausslet-rhf.md#rounding, with the count of one action.
inline Index energy_roundings(Index action, Index functions, Index occupied) {
    check_range(functions, occupied);
    return action + functions + occupied * occupied + 8;
}
// On one path through the repulsion of so many nuclei: at most nine for a term and three for the
// parts of the energy, and one for each pair.
inline Index nuclear_roundings(Index nuclei) {
    return gausslet_product::detail::product({nuclei, nuclei}) / 2 + 12;
}
inline Index image_roundings(Index action, Index occupied) { return action + 2 * occupied + 8; }

template <RealScalar Real, RealScalar Work>
Index action_roundings(const gausslet_product::ProductPlan<Real, Work>& plan) {
    const Index one = gausslet_product::one_body_roundings(plan);
    const Index two = gausslet_product::interaction_roundings(plan);
    return one > two ? one : two;
}

// Estimate of the rounding of one energy after so many roundings on a path, no bound: their
// errors as independent ones, and the parts in place of the sum of all absolute terms,
// docs/design/gausslet-rhf.md#allowance. The small factor comes before every sum, so that no sum of
// finite parts leaves the range.
template <RealScalar Real, RealScalar Work>
Real energy_noise(const EnergyParts<Real>& e, Index roundings) {
    // `Real` may not have this integer.
    const Real share = math::convert<Real>(math::sqrt(math::from_integer<Work>(roundings))) *
                       Real(scalar_traits<Real>::epsilon() / 2);
    const Real kinetic = share * e.kinetic, attraction = Real(share * e.one_electron) - kinetic;
    Real sum = math::abs(Real(share * e.nuclear));
    sum += math::abs(kinetic);
    sum += math::abs(attraction);
    sum += math::abs(Real(share * e.coulomb));
    sum += math::abs(Real(share * e.exchange));
    return sum;
}

// Whether so many roundings can be estimated at all.
template <RealScalar Real, RealScalar Work> bool countable(Index roundings) {
    return math::from_integer<Work>(roundings) *
               math::convert<Work>(Real(scalar_traits<Real>::epsilon() / 2)) <
           Work(1) / 2;
}

// The largest number of roundings on one path to the energy or to the residual.
template <RealScalar Real, RealScalar Work>
Index all_roundings(const gausslet_product::ProductPlan<Real, Work>& plan, Index occupied) {
    return std::max(energy_roundings(action_roundings(plan), plan.sizes().functions, occupied),
                    nuclear_roundings(gausslet::detail::size(plan.charges().size())));
}

// Whether every squared distance s of two nuclei has a relative rounding error: a square of a
// component that underflows is wrong by at most the smallest normal number, which is below
// eps s, eps the unit roundoff, for s above the limit here.
template <RealScalar Real> bool distances_relative(const system::Molecule<Real>& molecule) {
    const Real unit = scalar_traits<Real>::epsilon() / 2;
    const Real limit = math::sqrt(Real(scalar_traits<Real>::smallest_normal() / unit));
    const auto& nuclei = molecule.nuclei();
    for (std::size_t a = 0; a < nuclei.size(); ++a)
        for (std::size_t b = 0; b < a; ++b)
            if (!(system::internuclear_distance(nuclei[a], nuclei[b]) > limit))
                return false;
    return true;
}

// Whether `closed_shell_rounding` evaluates anything. Otherwise it returns no field at once.
template <RealScalar Real, RealScalar Work>
bool rounding_estimable(const gausslet_product::ProductPlan<Real, Work>& plan,
                        const system::Molecule<Real>& molecule, Index occupied) {
    return countable<Real, Work>(all_roundings(plan, occupied)) && distances_relative(molecule);
}

// Everything that underflow can take from the energy or from the norm of the residual, for one
// element of one action the `allowance`, and orbitals with elements up to `largest` >= 1,
// docs/design/gausslet-rhf.md#rounding.
template <RealScalar Work>
Work underflow_loss(Index functions, Index occupied, const Work& largest, const Work& allowance) {
    const Work elements = math::from_integer<Work>(functions * occupied);
    return 12 * elements * elements * math::integer_power(largest, Index(5)) * allowance;
}

// Whether this loss is below the unit roundoff of a sum of absolute terms, so that it need not
// be counted.
template <RealScalar Real, RealScalar Work>
bool underflow_negligible(const Work& loss, const Work& positive) {
    return !(loss > math::convert<Work>(Real(scalar_traits<Real>::epsilon() / 2)) * positive);
}

// The allowance of G2 for underflow in one action on numbers up to one: its bound for the
// vector zero.
template <RealScalar Real, RealScalar Work>
Work underflow_allowance(const ProductFactors<Real, Work>& factors) {
    const linalg::Vector<Real> zero(factors.plan().sizes().functions);
    Workspace<Real> workspace(factors.plan());
    const linalg::Vector<Work> one =
        gausslet_product::one_body_rounding(factors, zero.view(), workspace);
    const linalg::Vector<Work> two =
        gausslet_product::interaction_rounding(factors, zero.view(), workspace);
    return math::max(one(0), two(0));
}

} // namespace detail

// `fock` belongs to these factors and orbitals. One action in the preparation type for each
// pair of orbitals and one for the density.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ClosedShellErrors<Work> closed_shell_errors(const ProductFactors<Real, Work>& factors,
                                            linalg::ConstMatrixView<Real> orbitals,
                                            const ClosedShellFock<Real>& fock) {
    using gausslet_product::detail::times;
    using gausslet_product::detail::upper;
    const Index n = factors.plan().sizes().functions, occupied = orbitals.columns();
    detail::require(factors.has_interaction(), ErrorKind::invalid_input,
                    "Factors have no interaction");
    detail::check_orbitals(n, orbitals);
    detail::require(fock.epsilon.rows() == occupied && fock.epsilon.columns() == occupied &&
                        fock.image.rows() == n && fock.image.columns() == occupied,
                    ErrorKind::invalid_input, "Fock action of other orbitals");
    detail::check_range(n, occupied);
    const Work rounded = detail::charge_inflation<Real, Work>(occupied);
    const Work pairs = math::from_integer<Work>(2 * occupied);
    const gausslet_product::OneBodyErrors<Work> one = gausslet_product::one_body_errors(factors);
    const Work levels = detail::trace_norm<Work>(fock.epsilon);
    const Work kinetic = math::max(math::convert<Work>(fock.energy.kinetic), Work(0));

    Work interaction(0), weights(0);
    const auto add = [&](const linalg::Vector<Real>& charges, Index factor) {
        const gausslet_product::InteractionErrors<Work> e =
            gausslet_product::interaction_errors(factors, charges.view(), charges.view());
        interaction += math::from_integer<Work>(factor) * e.interaction;
        weights += math::from_integer<Work>(factor) * e.weights;
    };
    linalg::Vector<Real> density(n);
    for (Index a = 0; a < occupied; ++a) {
        detail::add_charges<Real>(orbitals.column(a), orbitals.column(a), density);
        for (Index b = 0; b <= a; ++b) {
            linalg::Vector<Real> charges(n);
            detail::add_charges<Real>(orbitals.column(a), orbitals.column(b), charges);
            add(charges, a == b ? 1 : 2);
        }
    }
    add(density, 2);
    const Work defect = math::from_integer<Work>(occupied) * orthonormality_defect<Work>(orbitals);
    return {upper(Work(pairs * Work((1 + one.metric) * one.kinetic))),
            upper(Work(pairs * one.attraction)),
            upper(times(one.metric, Work(kinetic + 2 * levels))),
            upper(Work(interaction * rounded)),
            upper(Work(weights * rounded)),
            upper(Work(2 * times(defect, levels)))};
}

// Rounding of `closed_shell_fock` and `occupied_residual`, by one more evaluation with
// absolute numbers on a copy of the factors, and one application of each operator for the
// allowance. An estimate: a number that is not finite is an error.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ClosedShellRounding<Work> closed_shell_rounding(const ProductFactors<Real, Work>& factors,
                                                linalg::ConstMatrixView<Real> orbitals) {
    using gausslet_product::detail::upper;
    detail::require(factors.has_interaction(), ErrorKind::invalid_input,
                    "Factors have no interaction");
    const Index n = factors.plan().sizes().functions, occupied = orbitals.columns();
    detail::check_orbitals(n, orbitals);
    // All that the evaluation below would refuse is refused here.
    const system::Molecule<Real> molecule = detail::molecule(factors.plan());
    system::nuclear_repulsion_energy(molecule);
    const Index action = detail::action_roundings(factors.plan());
    const Index roundings = detail::all_roundings(factors.plan(), occupied);
    if (!detail::rounding_estimable(factors.plan(), molecule, occupied))
        return {};
    const Work allowance = detail::underflow_allowance(factors);

    linalg::Matrix<Real> size(n, occupied);
    Work largest(1);
    for (Index a = 0; a < occupied; ++a)
        for (Index i = 0; i < n; ++i) {
            size(i, a) = math::abs(orbitals(i, a));
            largest = math::max(largest, math::convert<Work>(size(i, a)));
        }
    const ClosedShellFock<Real> positive =
        detail::closed_shell(factors.absolute(), Real(1), std::as_const(size).view());
    const Work energy = math::convert<Work>(positive.energy.total());
    const Work whole = gausslet_product::rounding_inflation<Real, Work>(roundings);
    const Work part =
        gausslet_product::rounding_inflation<Real, Work>(detail::image_roundings(action, occupied));
    // The absolute terms of the residual, and their rounding.
    linalg::Matrix<Work> terms(n, occupied), residual(n, occupied);
    for (Index a = 0; a < occupied; ++a)
        for (Index i = 0; i < n; ++i) {
            const Work image = math::convert<Work>(positive.image(i, a));
            Work sum = image, error = part * image;
            for (Index b = 0; b < occupied; ++b) {
                const Work c = math::convert<Work>(size(i, b));
                const Work epsilon = math::convert<Work>(positive.epsilon(b, a));
                sum += c * epsilon;
                error += whole * c * epsilon;
            }
            terms(i, a) = sum;
            residual(i, a) = error;
        }
    const Work scale = detail::norm<Work>(terms), vectors = detail::norm<Work>(residual);
    const Work loss = detail::underflow_loss(n, occupied, largest, allowance);
    if (!detail::underflow_negligible<Real, Work>(loss, energy) ||
        !detail::underflow_negligible<Real, Work>(loss, scale))
        return {};
    // The norm is formed from vectors not longer than scale + 2 vectors.
    const Work norm = detail::norm_error<Real, Work>(n * occupied) * Work(scale + 2 * vectors);
    return {upper(Work(whole * energy)), upper(Work(vectors + norm))};
}

} // namespace mahoqc::gausslet_scf

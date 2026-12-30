// The checks, the solver and the outcomes around the response equation. Order, texts and
// limits: docs/design/mp2-gradients.md, "Outcomes, errors and warnings".
#include "equation.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::response_gradient {
namespace {
using linalg::ConstMatrixView;
using linalg::ConstVectorView;
using linalg::SolverOutcome;
using linalg::Vector;
using linalg::VectorView;

[[noreturn]] void failure(const std::string& what) {
    throw Error(ErrorKind::numerical_failure, "Orbital response: " + what);
}
void fits(bool valid, const char* what) {
    if (!valid)
        throw Error(ErrorKind::internal_error,
                    std::string("Orbital response: inconsistent ") + what);
}

template <RealScalar R> bool shaped(ConstMatrixView<R> m, Index rows, Index columns) {
    return m.rows() == rows && m.columns() == columns;
}

// Finite and yet not the number that the form demands: what is not finite is refused later.
template <RealScalar R> bool differs(const R& x, const R& wanted) {
    return math::is_finite(x) && math::is_finite(wanted) && x != wanted;
}
template <RealScalar R> bool negative(const R& x) { return math::is_finite(x) && x < R(0); }
template <RealScalar R> bool not_positive(const R& x) { return math::is_finite(x) && x <= R(0); }

template <RealScalar R> void check_columns(const ResponseSpin<R>& s) {
    std::vector<int> seen(static_cast<std::size_t>(s.occupied));
    fits(std::ssize(s.frozen) + std::ssize(s.active) == s.occupied, "frozen and active orbitals");
    for (const auto list : {s.frozen, s.active}) {
        fits(std::ranges::is_sorted(list), "frozen and active orbitals");
        for (const Index i : list)
            fits(i >= 0 && i < s.occupied && ++seen[static_cast<std::size_t>(i)] == 1,
                 "frozen and active orbitals");
    }
}

// Step (1) of the order: shapes and forms.
template <RealScalar R>
void check_form(const ResponseOrbitals<R>& x, const CorrelationDensities<R>& y,
                const scf::ScfProblem<R>& p, const scf::Orthogonalization<R>& reduction,
                const symmetry::Adaptation<R>* adaptation, const ResponseOptions<R>& options) {
    const bool closed = x.method == scf::Method::rhf, common = x.method == scf::Method::rohf;
    fits(closed || common || x.method == scf::Method::uhf, "method");
    fits(x.spins.size() == (closed ? 1U : 2U), "number of orbital sets");
    fits(y.spin_summed == closed && y.sets.size() == x.spins.size(), "form of the densities");
    const ResponseCommon<R>& c = x.common;
    fits(common || (c.coefficients.columns() == 0 && c.labels.empty() && c.closed == 0 &&
                    c.open == 0 && c.virtuals == 0),
         "common orbitals");
    const Index k = p.overlap.rows(), n = x.spins.front().coefficients.columns();
    fits(k > 0 && n > 0 && n <= k && p.overlap.columns() == k &&
             p.eri_shape == std::array<Index, 4>{k, k, k, k} &&
             std::ssize(p.eri) / k / k / k == k && std::ssize(p.eri) % (k * k * k) == 0,
         "integrals");
    fits(reduction.spectrum.size() == k && shaped<R>(reduction.retained, k, n) &&
             shaped<R>(reduction.dropped, k, k - n),
         "overlap reduction");
    std::vector<scf::SpeciesBlock> blocks;
    if (adaptation != nullptr)
        for (const auto& b : adaptation->blocks)
            blocks.push_back({b.dimension, b.copies, b.offset, b.paired});
    if (common) {
        // The electrons first, so that no difference of two counts leaves the type.
        fits(0 <= p.n_beta && p.n_beta <= p.n_alpha && p.n_alpha <= n &&
                 shaped<R>(c.coefficients, k, n) && c.closed == p.n_beta &&
                 c.open == p.n_alpha - p.n_beta && c.virtuals == n - p.n_alpha,
             "common orbitals");
        // Their number is that of the labels of the spins, which follow with the same species.
        fits(scf::whole_copies(blocks, c.labels, std::array{c.closed, p.n_alpha}),
             "orbital labels");
    }
    for (std::size_t at = 0; at < x.spins.size(); ++at) {
        const ResponseSpin<R>& s = x.spins[at];
        fits(shaped<R>(s.coefficients, k, n) && s.energies.size() == n && shaped<R>(s.fock, n, n) &&
                 shaped<R>(s.density, k, k) && shaped<R>(s.fock_ao, k, k) &&
                 (common ? shaped<R>(s.rotation, n, n) : s.rotation.columns() == 0) &&
                 s.occupied >= 0 && s.occupied <= n &&
                 s.occupied == (at == 0 ? p.n_alpha : p.n_beta) &&
                 (!closed || p.n_beta == s.occupied),
             "orbitals");
        check_columns(s);
        fits(std::ssize(s.labels) == (adaptation != nullptr ? n : 0) &&
                 scf::whole_copies(blocks, s.labels, std::array<Index, 1>{s.occupied}),
             "orbital labels");
        // Partners of one copy are frozen together or not at all, as in the energy.
        for (Index i = 1; !s.labels.empty() && i < s.occupied; ++i)
            fits(s.labels[static_cast<std::size_t>(i)].row == 0 ||
                     std::ranges::binary_search(s.frozen, i) ==
                         std::ranges::binary_search(s.frozen, i - 1),
                 "orbital labels");
        const ConstMatrixView<R>&d = y.sets[at].correction, &theta = y.sets[at].theta;
        fits(shaped<R>(d, n, n) && shaped<R>(theta, k, n), "densities");
        // Symmetric, nothing of a frozen orbital. Elements between the spaces are allowed for every
        // method, RSP-EQ-028 to RSP-EQ-030 and RSP-AS-007; the U of ROHF has none.
        for (Index q = 0; q < n; ++q) {
            const bool frozen = std::ranges::binary_search(s.frozen, q);
            for (Index r = 0; r < n; ++r) {
                const bool apart = (r < s.occupied) != (q < s.occupied);
                fits(!differs(d(r, q), d(q, r)) && !(frozen && differs(d(r, q), R(0))),
                     "elements of the density correction");
                fits(!common || !apart || !differs(s.rotation(r, q), R(0)),
                     "elements of the rotation of a spin");
            }
            for (Index m = 0; frozen && m < k; ++m)
                fits(!differs(theta(m, q), R(0)), "columns of Theta of a frozen orbital");
        }
    }
    fits(!not_positive<R>(options.threshold) && options.max_iterations >= 1 &&
             !negative<R>(x.gap) && !not_positive<R>(x.orbital_gradient),
         "options or limits");
}

// Step (2): what is used must be finite.
template <RealScalar R>
void check_finite(const ResponseOrbitals<R>& x, const CorrelationDensities<R>& y,
                  const scf::ScfProblem<R>& p, const scf::Orthogonalization<R>& reduction,
                  const ResponseOptions<R>& options) {
    const auto number = [](const R& value, const char* what) {
        if (!math::is_finite(value))
            failure(std::string("nonfinite ") + what);
    };
    const auto matrix = [&](ConstMatrixView<R> m, const char* what) {
        for (Index q = 0; q < m.columns(); ++q)
            for (Index r = 0; r < m.rows(); ++r)
                number(m(r, q), what);
    };
    matrix(p.overlap, "overlap");
    for (const R& value : p.eri)
        number(value, "AO repulsion");
    for (Index i = 0; i < reduction.spectrum.size(); ++i)
        number(reduction.spectrum(i), "overlap eigenvalue");
    matrix(x.common.coefficients, "common coefficients");
    for (std::size_t at = 0; at < x.spins.size(); ++at) {
        const ResponseSpin<R>& s = x.spins[at];
        matrix(s.coefficients, "coefficients");
        matrix(s.rotation, "rotation of a spin");
        for (Index i = 0; i < s.energies.size(); ++i)
            number(s.energies(i), "orbital energy");
        matrix(s.fock, "Fock matrix over the orbitals");
        matrix(s.density, "density");
        matrix(s.fock_ao, "Fock matrix over the basis functions");
        matrix(y.sets[at].correction, "density correction");
        matrix(y.sets[at].theta, "Theta");
    }
    number(x.gap, "gap gate");
    number(x.orbital_gradient, "limit of the orbital gradient");
    number(options.threshold, "response threshold");
}

// Steps (3) to (5), but for the quotients in Equation: the retained space and the core are
// resolved, RSP-AS-003, and every number that the equation divides by is finite. Division by an
// infinity would give a finite zero, which no test of the result can see; all other numbers beyond
// the range stay visible. ROHF divides by differences of other levels, which CommonRotations tests.
template <RealScalar R>
void check_gaps(const ResponseOrbitals<R>& x, const scf::Orthogonalization<R>& reduction) {
    const Index dropped = reduction.dropped.columns();
    if (dropped > 0) {
        const auto& s = reduction.spectrum;
        const R gate =
            R(64) * scalar_traits<R>::epsilon() * math::max(R(1), s(s.size() - 1)); // as M5
        const R gap = s(dropped) - s(dropped - 1);
        if (!(gap >= gate))
            failure("the gap between the retained and the dropped overlap eigenvalues=" +
                    format_decimal(gap) + " must be at least " + format_decimal(gate));
    }
    for (const ResponseSpin<R>& s : x.spins)
        for (const Index m : s.frozen)
            for (const Index i : s.active)
                fits(s.energies(i) - s.energies(m) > x.gap, "gap between frozen and active levels");
    for (const ResponseSpin<R>& s : x.spins) {
        for (const Index m : s.frozen)
            for (const Index i : s.active)
                if (!math::is_finite(R(R(2) * (s.energies(i) - s.energies(m)))))
                    failure("nonfinite double gap between frozen and active levels");
        for (Index i = 0; x.method != scf::Method::rohf && i < s.occupied; ++i)
            for (Index a = s.occupied; a < s.energies.size(); ++a)
                if (!math::is_finite(R(s.energies(a) - s.energies(i))))
                    failure("nonfinite gap between occupied and virtual levels");
    }
}
} // namespace

template <RealScalar R> ResponseOptions<R> default_response_options() {
    return {scf::default_options<R>().orbital_gradient, 200, false};
}

template <RealScalar R>
RelaxedDensities<R>
relaxed_densities(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
                  const scf::ScfProblem<R>& problem, const scf::Orthogonalization<R>& reduction,
                  const symmetry::Adaptation<R>* adaptation, const ResponseOptions<R>& options) {
    check_form(orbitals, densities, problem, reduction, adaptation, options);
    check_finite(orbitals, densities, problem, reduction, options);
    check_gaps(orbitals, reduction);

    const detail::Equation<R> equation(orbitals, densities, problem, options.compensated);
    ResponseSolution<R> response;
    response.threshold =
        options.as_given ? options.threshold
                         : math::min(options.threshold, default_response_options<R>().threshold);
    response.resolution = orbitals.orbital_gradient / detail::preconditioner_floor<R>();
    if (!math::is_finite(response.resolution))
        failure("nonfinite resolution");
    // The last product of a run that is solved is that of the recomputed residual.
    Vector<R> residuals(equation.size());
    const linalg::SymmetricSystem<R> system{
        [&](ConstVectorView<R> v, VectorView<R> image) {
            equation.apply(v, image);
            for (Index i = 0; i < image.size(); ++i)
                residuals(i) = image(i);
        },
        [&](ConstVectorView<R> v, VectorView<R> image) { equation.precondition(v, image); }};
    const Vector<R>& y = equation.right_hand_side();
    const linalg::SymmetricSolution<R> found = linalg::solve_symmetric<R>(
        system, y, {response.threshold, options.max_iterations, response.resolution});
    const auto numbers = [&]() -> std::string {
        return ": residual=" + format_decimal(found.residual) + " must be at most " +
               format_decimal(response.threshold);
    };
    switch (found.outcome) {
    case SolverOutcome::solved:
        break;
    case SolverOutcome::not_converged:
        throw Error(ErrorKind::not_converged, "Orbital response: the response equation did not "
                                              "converge after " +
                                                  std::to_string(found.iterations) + " steps" +
                                                  numbers());
    case SolverOutcome::no_progress:
        failure("the response solver did not reach the threshold" + numbers() +
                "; largest multiplier=" + format_decimal(found.largest_element));
    case SolverOutcome::invalid_arithmetic:
        failure("invalid arithmetic in the response solver");
    }
    for (Index i = 0; i < y.size(); ++i)
        residuals(i) = y(i) - residuals(i);

    RelaxedDensities<R> out =
        equation.relax(found.solution, residuals, reduction.dropped.columns() > 0);
    response.iterations = found.iterations;
    response.residual_checks = found.residual_checks;
    response.residual = found.residual;
    response.largest_multiplier = found.largest_element;
    response.negative_curvature = found.negative_curvature;
    response.near_singular = found.near_singular;
    if (response.negative_curvature)
        out.warnings.emplace_back(negative_curvature_warning);
    if (response.near_singular)
        out.warnings.emplace_back(near_singular_warning);
    out.response = std::move(response);
    return out;
}

#define MAHOQC_INSTANTIATE_RESPONSE(Real)                                                          \
    template ResponseOptions<Real> default_response_options<Real>();                               \
    template RelaxedDensities<Real> relaxed_densities<Real>(                                       \
        const ResponseOrbitals<Real>&, const CorrelationDensities<Real>&,                          \
        const scf::ScfProblem<Real>&, const scf::Orthogonalization<Real>&,                         \
        const symmetry::Adaptation<Real>*, const ResponseOptions<Real>&)
MAHOQC_INSTANTIATE_RESPONSE(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_RESPONSE(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_RESPONSE(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_RESPONSE(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_RESPONSE

} // namespace mahoqc::response_gradient

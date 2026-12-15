// The Hartree-Fock adapter to the provider interface of `optimization` and
// the symmetry constraint (M5 part C): docs/design/gradients.md, "Hartree-Fock
// adapters in `scf_gradient`", "Symmetry constraint", "Symmetry interaction"
// and "Clarified in implementation, M5 part C".
#include "mahoqc/scf_gradient/optimization_provider.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <utility>

namespace mahoqc::scf_gradient {
namespace {
using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::Transpose;

[[noreturn]] void inconsistent(const std::string& message) {
    throw Error(ErrorKind::internal_error, "scf_gradient: " + message);
}

[[noreturn]] void numerical(const std::string& message) { throw Error(ErrorKind::numerical_failure, message); }

template <class R> Matrix<R> product(ConstMatrixView<R> a, ConstMatrixView<R> b, Transpose ta = Transpose::none,
                                     Transpose tb = Transpose::none) {
    Matrix<R> result(ta == Transpose::none ? a.rows() : a.columns(), tb == Transpose::none ? b.columns() : b.rows());
    linalg::multiply(ta, tb, R(1), a, b, R(0), result.view());
    return result;
}

template <class R> void symmetrize(Matrix<R>& a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = j + 1; i < a.rows(); ++i) { a(i, j) = a(j, i) = a(i, j) / R(2) + a(j, i) / R(2); }
    }
}

template <class R> Matrix<R> columns(ConstMatrixView<R> a, Index first, Index count) {
    Matrix<R> result(a.rows(), count);
    for (Index j = 0; j < count; ++j) {
        for (Index i = 0; i < a.rows(); ++i) { result(i, j) = a(i, first + j); }
    }
    return result;
}

// C (C^T S C)^(-1/2); the smallest eigenvalue of C^T S C must exceed
// 64 e max(1, largest) (docs/design/gradients.md, "Clarified in
// implementation, M5 part C").
template <class R> Matrix<R> lowdin(const Matrix<R>& c, const Matrix<R>& s) {
    const Index n = c.columns();
    if (n == 0) { return c.clone(); }
    const Matrix<R> sc = product<R>(s, c);
    Matrix<R> m = product<R>(c, sc, Transpose::transpose);
    symmetrize(m);
    linalg::Vector<R> values(n);
    linalg::symmetric_eigen(m.view(), values.view());
    const R gate = R(64) * scalar_traits<R>::epsilon() * math::max(R(1), values(n - 1));
    if (!(values(0) > gate)) {
        numerical("The carried occupied orbitals lose rank at the new geometry (smallest metric eigenvalue " +
                  format_decimal(values(0)) + ")");
    }
    Matrix<R> scaled(n, n);
    for (Index j = 0; j < n; ++j) {
        const R factor = R(1) / math::sqrt(values(j));
        for (Index i = 0; i < n; ++i) { scaled(i, j) = m(i, j) * factor; }
    }
    const Matrix<R> inverse_root = product<R>(scaled, m, Transpose::none, Transpose::transpose);
    return product<R>(c, inverse_root);
}

template <class R> std::array<R, 3> apply(const symmetry::Frame<R>& q, const std::array<R, 3>& v) {
    std::array<R, 3> result{R(0), R(0), R(0)};
    for (std::size_t r = 0; r < 3; ++r) { result[r] = q[0][r] * v[0] + q[1][r] * v[1] + q[2][r] * v[2]; }
    return result;
}

// T_g as a 3 N x 3 N matrix: (T v)_{pi(A)} = Q v_A, so T(3 pi(A) + r, 3 A + c) = Q(r, c).
template <class R> Matrix<R> action_matrix(const symmetry::Operation<R>& op, Index atoms) {
    if (std::ssize(op.permutation) != atoms) { inconsistent("symmetry operation does not act on the nuclei"); }
    Matrix<R> t(3 * atoms, 3 * atoms);
    for (Index a = 0; a < atoms; ++a) {
        const Index image = op.permutation[static_cast<std::size_t>(a)];
        if (image < 0 || image >= atoms) { inconsistent("invalid symmetry permutation"); }
        for (Index c = 0; c < 3; ++c) {
            for (Index r = 0; r < 3; ++r) {
                t(3 * image + r, 3 * a + c) = op.matrix[static_cast<std::size_t>(c)][static_cast<std::size_t>(r)];
            }
        }
    }
    return t;
}

// Whether `found` is strictly larger than `kept`: the orthogonal group above
// axial groups above finite groups, finite groups by their order.
template <class R> bool strictly_larger(const symmetry::PointGroup<R>& found, const symmetry::PointGroup<R>& kept) {
    const auto level = [](const symmetry::PointGroup<R>& g) -> int {
        if (!g.continuous) { return 0; }
        return g.rank == 0 ? 2 : 1;
    };
    if (level(found) != level(kept)) { return level(found) > level(kept); }
    return level(found) == 0 && found.operations.size() > kept.operations.size();
}

} // namespace

template <RealScalar Real>
Matrix<Real> carry_orbitals(const Matrix<Real>& occupied, const Matrix<Real>& s, const Matrix<Real>& x, Index closed) {
    const Index k = s.rows(), n = occupied.columns();
    if (occupied.rows() != k || x.rows() != k || closed < 0 || closed > n) { inconsistent("carried orbitals of the wrong shape"); }
    // Pi_S C = X (X^T (S C)).
    const Matrix<Real> sc = product<Real>(s, occupied);
    const Matrix<Real> coordinates = product<Real>(x, sc, Transpose::transpose);
    const Matrix<Real> projected = product<Real>(x, coordinates);
    if (closed == 0 || closed == n) { return lowdin(projected, s); }
    Matrix<Real> first = lowdin(columns<Real>(projected, 0, closed), s);
    Matrix<Real> open = columns<Real>(projected, closed, n - closed);
    // Remove the span of the orthonormal closed block in the S metric.
    const Matrix<Real> s_open = product<Real>(s, open);
    const Matrix<Real> overlap = product<Real>(first, s_open, Transpose::transpose);
    const Matrix<Real> removed = product<Real>(first, overlap);
    for (Index j = 0; j < open.columns(); ++j) {
        for (Index i = 0; i < k; ++i) { open(i, j) -= removed(i, j); }
    }
    const Matrix<Real> second = lowdin(open, s);
    Matrix<Real> result(k, n);
    for (Index j = 0; j < n; ++j) {
        for (Index i = 0; i < k; ++i) { result(i, j) = j < closed ? first(i, j) : second(i, j - closed); }
    }
    return result;
}

template <RealScalar Real>
Real smallest_overlap(const Matrix<Real>& a, const Matrix<Real>& s, const Matrix<Real>& b) {
    const Index n = a.columns();
    if (b.columns() != n) { inconsistent("overlap blocks of different widths"); }
    if (n == 0) { return Real(1); }
    const Matrix<Real> sb = product<Real>(s, b);
    const Matrix<Real> m = product<Real>(a, sb, Transpose::transpose);
    Matrix<Real> mm = product<Real>(m, m, Transpose::transpose);
    symmetrize(mm);
    linalg::Vector<Real> values(n);
    linalg::symmetric_eigen(mm.view(), values.view());
    return math::sqrt(math::max(Real(0), values(0)));
}

template <RealScalar Real>
optimization::SymmetryConstraint<Real> symmetry_constraint(const symmetry::PointGroup<Real>& group, Index atoms) {
    const Index n = 3 * atoms;
    Matrix<Real> pi(n, n);
    const auto operations = covariance_operations(group, atoms);
    if (operations.empty()) { inconsistent("a group without operations"); }
    if (!group.continuous) {
        // The average of T_g over the finite group.
        for (const auto& op : operations) {
            const Matrix<Real> t = action_matrix(op, atoms);
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < n; ++i) { pi(i, j) += t(i, j); }
            }
        }
        const Real order = math::from_integer<Real>(static_cast<std::int64_t>(operations.size()));
        for (Index j = 0; j < n; ++j) {
            for (Index i = 0; i < n; ++i) { pi(i, j) /= order; }
        }
    } else {
        // The common fixed space of the generators: the null space of
        // M = sum_g (T_g - I)^T (T_g - I). The generators (quarter turns,
        // mirrors, inversion) move every vector outside the fixed space with
        // an eigenvalue of M of at least 2, so the eigenvectors with
        // eigenvalue below 1 span the fixed space.
        Matrix<Real> m(n, n);
        for (const auto& op : operations) {
            Matrix<Real> d = action_matrix(op, atoms);
            for (Index i = 0; i < n; ++i) { d(i, i) -= Real(1); }
            const Matrix<Real> dd = product<Real>(d, d, Transpose::transpose);
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < n; ++i) { m(i, j) += dd(i, j); }
            }
        }
        symmetrize(m);
        linalg::Vector<Real> values(n);
        linalg::symmetric_eigen(m.view(), values.view());
        for (Index c = 0; c < n; ++c) {
            if (!(values(c) < Real(1))) { continue; }
            for (Index j = 0; j < n; ++j) {
                for (Index i = 0; i < n; ++i) { pi(i, j) += m(i, c) * m(j, c); }
            }
        }
    }
    symmetrize(pi);
    return {group.center, std::move(pi)};
}

template <RealScalar Real> Real energy_scale(const scf::ScfResult<Real>& result) {
    return Real(Real(math::abs(result.one_electron)) + Real(math::abs(result.two_electron)) + result.nuclear_repulsion);
}

template <RealScalar Real>
HartreeFockEvaluator<Real>::HartreeFockEvaluator(EvaluatorSettings<Real> settings, FirstEvaluation<Real> first)
    : settings_(std::move(settings)), first_(std::move(first)) {
    if (!settings_.basis) { inconsistent("evaluator without a basis factory"); }
    if ((settings_.working == nullptr) != (settings_.catalogue == nullptr)) { inconsistent("incomplete symmetry policy"); }
}

template <RealScalar Real> const EvaluationRecord<Real>* HartreeFockEvaluator<Real>::record(Index number) const {
    const auto found = records_.find(number);
    return found == records_.end() ? nullptr : &found->second;
}

template <RealScalar Real>
optimization::Evaluation<Real> HartreeFockEvaluator<Real>::evaluate(const Matrix<Real>& geometry,
                                                                    std::optional<Index> start) {
    const auto& nuclei = settings_.molecule.nuclei();
    const Index atoms = static_cast<Index>(nuclei.size());
    if (geometry.rows() != 3 || geometry.columns() != atoms) { inconsistent("geometry of the wrong shape"); }
    const Index number = ++count_;
    const bool uhf = settings_.options.method == scf::Method::uhf;
    const bool rohf = settings_.options.method == scf::Method::rohf;
    if (number == 1) {
        if (start) { inconsistent("the first evaluation has no start"); }
        for (Index a = 0; a < atoms; ++a) {
            for (Index d = 0; d < 3; ++d) {
                if (geometry(d, a) != nuclei[static_cast<std::size_t>(a)].position[static_cast<std::size_t>(d)]) {
                    inconsistent("the first evaluation is not at the first geometry");
                }
            }
        }
        orbitals_.emplace(1, Orbitals{first_.occupied.clone(),
                                      first_.occupied_beta ? std::optional{first_.occupied_beta->clone()} : std::nullopt,
                                      first_.labels});
        optimization::Evaluation<Real> evaluation;
        evaluation.energy = first_.energy;
        evaluation.energy_scale = first_.energy_scale;
        evaluation.gradient = first_.gradient.clone();
        evaluation.symmetry_defect = first_.symmetry_defect;
        evaluation.inner_iterations = first_.scf_iterations;
        evaluation.warnings = first_.warnings;
        return evaluation;
    }
    if (!start || orbitals_.find(*start) == orbitals_.end()) { inconsistent("unknown start evaluation"); }
    // Only `start` and this evaluation can be a later start or the final
    // point (the optimizer steps from its current accepted point): release
    // the orbitals and records of every other evaluation.
    std::erase_if(orbitals_, [&](const auto& entry) -> bool { return entry.first != *start; });
    std::erase_if(records_, [&](const auto& entry) -> bool { return entry.first != *start; });
    const Orbitals& source = orbitals_.at(*start);

    // The molecule, basis and integrals at the new geometry.
    std::vector<std::array<Real, 3>> positions(static_cast<std::size_t>(atoms));
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) {
            positions[static_cast<std::size_t>(a)][static_cast<std::size_t>(d)] = geometry(d, a);
        }
    }
    system::Molecule<Real> molecule = settings_.molecule.with_positions(positions);
    const Real nuclear = system::nuclear_repulsion_energy(molecule);
    const basis::BasisSet<Real> basis = settings_.basis(molecule);
    const auto computed = integrals::compute_integrals(molecule, basis);
    const auto& set = settings_.kind == basis::FunctionKind::spherical ? computed.spherical : computed.cartesian;
    const auto& matrices = set.one_electron;
    const auto counts = molecule.electron_counts();
    const Index k = matrices.overlap.rows();
    const scf::ScfProblem<Real> problem{
        matrices.overlap, matrices.kinetic_energy, matrices.nuclear_attraction,
        {set.electron_repulsion.data(), static_cast<std::size_t>(set.electron_repulsion.size())},
        {set.electron_repulsion.dimension(0), set.electron_repulsion.dimension(1), set.electron_repulsion.dimension(2),
         set.electron_repulsion.dimension(3)},
        counts.alpha, counts.beta, nuclear};

    // The retained rank must not change (owner D3; GRD-AS-002).
    const auto reduction = scf::reduce_overlap<Real>(matrices.overlap, settings_.options.overlap_eigenvalue, counts.alpha);
    const Index retained = reduction.x.columns(), dropped = k - retained;
    if (retained != first_.retained || dropped != first_.dropped) {
        numerical("The retained overlap rank changed from " + std::to_string(first_.retained) + " (" +
                  std::to_string(first_.dropped) + " dropped) at the first evaluation to " + std::to_string(retained) +
                  " (" + std::to_string(dropped) + " dropped); the energy surface is discontinuous there (GRD-AS-002)");
    }

    // The carried guess.
    scf::ScfGuess<Real> guess;
    guess.occupied = carry_orbitals(source.occupied, matrices.overlap, reduction.x, rohf ? counts.beta : Index{0});
    if (uhf) { guess.beta = carry_orbitals(*source.beta, matrices.overlap, reduction.x, Index{0}); }
    if (settings_.working != nullptr) {
        for (std::size_t s = 0; s < 2; ++s) {
            const Index occupied = s == 0 ? counts.alpha : (uhf ? counts.beta : Index{0});
            for (Index j = 0; j < occupied; ++j) {
                guess.labels[s].push_back(source.labels[s].at(static_cast<std::size_t>(j)));
            }
        }
    }
    const Matrix<Real> carried_alpha = guess.occupied.clone();
    const std::optional<Matrix<Real>> carried_beta = guess.beta ? std::optional{guess.beta->clone()} : std::nullopt;

    // The symmetry policy at the new geometry: the fixed working group.
    scf::ScfOptions<Real> options = settings_.options;
    struct Blocked {
        symmetry::Adaptation<Real> adapted;
        scf::Blocking<Real> view;
    };
    Blocked blocked;
    if (settings_.working != nullptr) {
        options.prepare = [&](Matrix<Real>& x) -> const scf::Blocking<Real>& {
            blocked.adapted = symmetry::adapt(*settings_.working, *settings_.catalogue, basis, matrices.overlap, x,
                                              symmetry::FrameMode::refine);
            x = blocked.adapted.frame.clone();
            blocked.view.transform = &blocked.adapted.retained;
            blocked.view.blocks.clear();
            blocked.view.actions.clear();
            for (const auto& b : blocked.adapted.blocks) {
                blocked.view.blocks.push_back({b.dimension, b.copies, b.offset, b.paired});
            }
            for (const auto& [action, scale] : blocked.adapted.checks) { blocked.view.actions.emplace_back(action.view(), scale); }
            blocked.view.fixed = settings_.occupations;
            blocked.view.descend = [](scf::PartialFill) {
                numerical("The SCF at this geometry requests a symmetry descent; the working group is fixed for the "
                          "optimization");
            };
            return blocked.view;
        };
    } else {
        options.prepare = nullptr;
    }
    scf::ScfResult<Real> result = scf::solve<Real>(problem, options, guess);

    // The gradient, with the covariance check of the fixed group.
    const GradientProblem<Real> gradient_problem{molecule,         basis,  settings_.kind,
                                                 problem,          result, settings_.options.method,
                                                 settings_.options.overlap_eigenvalue, settings_.working,
                                                 settings_.working != nullptr};
    Gradient<Real> gradient = hf_gradient(gradient_problem);

    // The branch diagnostic: per spin, the smallest singular value of
    // C_new,occ^T S C_guess,occ in the new metric; the smaller of the spins.
    const Matrix<Real> new_alpha = columns<Real>(result.coefficients, 0, counts.alpha);
    Real continuity = smallest_overlap(new_alpha, matrices.overlap, carried_alpha);
    if (uhf) {
        const Matrix<Real> new_beta = columns<Real>(result.unrestricted->coefficients_beta, 0, counts.beta);
        continuity = math::min(continuity, smallest_overlap(new_beta, matrices.overlap, *carried_beta));
    } else if (rohf) {
        const Matrix<Real> closed_new = columns<Real>(result.coefficients, 0, counts.beta);
        const Matrix<Real> closed_guess = columns<Real>(carried_alpha, 0, counts.beta);
        continuity = math::min(continuity, smallest_overlap(closed_new, matrices.overlap, closed_guess));
    }

    optimization::Evaluation<Real> evaluation;
    evaluation.energy = result.total;
    evaluation.energy_scale = energy_scale(result);
    evaluation.gradient = gradient.total.clone();
    evaluation.continuity = continuity;
    evaluation.symmetry_defect =
        settings_.working != nullptr ? gradient.diagnostics.symmetry_defect : std::optional<Real>{};
    evaluation.inner_iterations = static_cast<Index>(result.history.size());
    evaluation.warnings = gradient.warnings;
    if (result.ambiguous_filling) { evaluation.warnings.push_back("Alternative whole-copy occupations at an energy tie"); }

    // A strictly larger group at this geometry is a warning; the run keeps its group.
    std::optional<std::string> larger;
    if (settings_.working != nullptr && settings_.detected != nullptr) {
        try {
            const symmetry::PointGroup<Real> found = symmetry::detect(molecule, settings_.detection);
            if (strictly_larger(found, *settings_.detected)) {
                larger = found.name;
                evaluation.warnings.push_back("Larger point group " + found.name +
                                              " detected during the optimization; the run keeps " +
                                              settings_.working->name);
            }
        } catch (const Error&) {
            // Detection failing at a later geometry leaves the kept group in force.
        }
    }

    Orbitals kept{new_alpha.clone(),
                  uhf ? std::optional{columns<Real>(result.unrestricted->coefficients_beta, 0, counts.beta)} : std::nullopt,
                  result.labels};
    orbitals_.emplace(number, std::move(kept));
    records_.emplace(number, EvaluationRecord<Real>{std::move(molecule), std::move(result), std::move(gradient), larger});
    return evaluation;
}

template <RealScalar Real>
optimization::Provider<Real> make_optimization_provider(std::shared_ptr<HartreeFockEvaluator<Real>> evaluator) {
    if (!evaluator) { inconsistent("no evaluator"); }
    return optimization::Provider<Real>{
        [evaluator](const Matrix<Real>& geometry, std::optional<Index> start) -> optimization::Evaluation<Real> {
            return evaluator->evaluate(geometry, start);
        },
        evaluator->settings().options.orbital_gradient, evaluator->settings().molecule};
}

#define MAHOQC_INSTANTIATE_OPTIMIZATION_PROVIDER(Real)                                                                \
    template Real energy_scale<Real>(const scf::ScfResult<Real>&);                                                    \
    template class HartreeFockEvaluator<Real>;                                                                        \
    template optimization::Provider<Real> make_optimization_provider<Real>(std::shared_ptr<HartreeFockEvaluator<Real>>); \
    template Matrix<Real> carry_orbitals<Real>(const Matrix<Real>&, const Matrix<Real>&, const Matrix<Real>&, Index); \
    template Real smallest_overlap<Real>(const Matrix<Real>&, const Matrix<Real>&, const Matrix<Real>&);              \
    template optimization::SymmetryConstraint<Real> symmetry_constraint<Real>(const symmetry::PointGroup<Real>&, Index)
MAHOQC_INSTANTIATE_OPTIMIZATION_PROVIDER(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_OPTIMIZATION_PROVIDER(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_OPTIMIZATION_PROVIDER(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_OPTIMIZATION_PROVIDER(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_OPTIMIZATION_PROVIDER

} // namespace mahoqc::scf_gradient

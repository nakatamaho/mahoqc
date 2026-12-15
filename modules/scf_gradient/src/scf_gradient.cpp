// Analytic Hartree-Fock gradients, docs/design/gradients.md, "Hartree-Fock
// gradient (part B)" and "Clarified in implementation, M5 part B".
#include "mahoqc/scf_gradient/scf_gradient.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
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

[[noreturn]] void numerical(const std::string& message) {
    throw Error(ErrorKind::numerical_failure, message);
}

template <class R> Matrix<R> product(ConstMatrixView<R> a, ConstMatrixView<R> b,
                                     Transpose ta = Transpose::none,
                                     Transpose tb = Transpose::none) {
    Matrix<R> result(ta == Transpose::none ? a.rows() : a.columns(),
                     tb == Transpose::none ? b.columns() : b.rows());
    linalg::multiply(ta, tb, R(1), a, b, R(0), result.view());
    return result;
}

// Triangle averaging, as the SCF symmetrizes its densities.
template <class R> void symmetrize(Matrix<R>& a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = j + 1; i < a.rows(); ++i) {
            a(i, j) = a(j, i) = a(i, j) / R(2) + a(j, i) / R(2);
        }
    }
}

template <class R> bool finite(ConstMatrixView<R> a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) {
            if (!math::is_finite(a(i, j))) { return false; }
        }
    }
    return true;
}

// e^(n/d), evaluated as the M3 thresholds (docs/design/scf.md, "Thresholds").
template <class R> R epsilon_power(int numerator, int denominator) {
    const R epsilon = scalar_traits<R>::epsilon();
    return math::exp(R((R(numerator) / R(denominator)) * math::log(epsilon)));
}

template <class R> Index shell_size(const basis::BasisSet<R>& basis, Index shell,
                                    basis::FunctionKind kind) {
    const Index last = static_cast<Index>(basis.shells().size()) - 1;
    const Index next = shell == last ? basis.function_count(kind)
                                     : basis.first_function(shell + 1, kind);
    return next - basis.first_function(shell, kind);
}

template <class R> std::array<R, 3> apply(const symmetry::Frame<R>& q, const R* v) {
    // Frame holds columns: (Q v)_r = sum_c q[c][r] v_c.
    std::array<R, 3> result{R(0), R(0), R(0)};
    for (std::size_t r = 0; r < 3; ++r) {
        result[r] = q[0][r] * v[0] + q[1][r] * v[1] + q[2][r] * v[2];
    }
    return result;
}

// The generators of a continuous group used for the covariance defect
// (clarified in implementation, M5 part B): for an axial group the fourfold
// rotation about the axis and the mirror with the stored normal, both fixing
// every nucleus, and the inversion with the reversal permutation when the
// group has one; for the orthogonal group of an atom the fourfold rotations
// about the first and the third axis and the inversion.
template <class R> std::vector<symmetry::Operation<R>> continuous_generators(
    const symmetry::PointGroup<R>& group, Index atoms) {
    symmetry::Indices identity(static_cast<std::size_t>(atoms));
    for (Index a = 0; a < atoms; ++a) { identity[static_cast<std::size_t>(a)] = a; }
    const auto fourfold = [&](const symmetry::Site<R>& axis) {
        // Q = a a^T + [a]_x, the rotation by a quarter turn about the unit axis a.
        symmetry::Frame<R> q{};
        for (std::size_t c = 0; c < 3; ++c) {
            for (std::size_t r = 0; r < 3; ++r) { q[c][r] = axis[r] * axis[c]; }
        }
        q[1][0] -= axis[2];
        q[2][0] += axis[1];
        q[0][1] += axis[2];
        q[2][1] -= axis[0];
        q[0][2] -= axis[1];
        q[1][2] += axis[0];
        return symmetry::Operation<R>{q, identity, 1};
    };
    symmetry::Frame<R> inversion{};
    for (std::size_t c = 0; c < 3; ++c) {
        for (std::size_t r = 0; r < 3; ++r) { inversion[c][r] = R(c == r ? -1 : 0); }
    }
    std::vector<symmetry::Operation<R>> result;
    if (group.rank != 0) {
        result.push_back(fourfold(group.axes[2]));
        const auto& n = group.axes[1];
        symmetry::Frame<R> mirror{};
        for (std::size_t c = 0; c < 3; ++c) {
            for (std::size_t r = 0; r < 3; ++r) {
                mirror[c][r] = R(c == r ? 1 : 0) - R(2) * n[r] * n[c];
            }
        }
        result.push_back({mirror, identity, 1});
        if (!group.reversal.empty()) { result.push_back({inversion, group.reversal, 1}); }
    } else {
        result.push_back(fourfold(group.axes[0]));
        result.push_back(fourfold(group.axes[2]));
        result.push_back({inversion, identity, 1});
    }
    return result;
}

template <class R> void require_finite_term(const Matrix<R>& term, const char* name) {
    if (!finite<R>(term)) {
        numerical(std::string("The ") + name + " term of the gradient is not finite");
    }
}

} // namespace

template <RealScalar Real> Real gradient_symmetry_gate(const Real& term_scale) {
    const Real epsilon = scalar_traits<Real>::epsilon();
    const Real max_force = Real(16) * epsilon_power<Real>(1, 2);
    const Real scaled = Real(256) * epsilon * std::max(Real(1), term_scale);
    return std::min(scaled, Real(max_force / Real(4)));
}

template <RealScalar Real>
std::vector<symmetry::Operation<Real>> covariance_operations(const symmetry::PointGroup<Real>& group, Index atoms) {
    return group.continuous ? continuous_generators(group, atoms) : group.operations;
}

template <RealScalar Real>
Real symmetry_defect(const Matrix<Real>& g, const symmetry::PointGroup<Real>& group) {
    const Index atoms = g.columns();
    if (g.rows() != 3) { inconsistent("gradient must have three rows"); }
    const auto operations = covariance_operations(group, atoms);
    Real defect(0);
    for (const auto& operation : operations) {
        if (std::ssize(operation.permutation) != atoms) {
            inconsistent("symmetry operation does not act on the nuclei of the gradient");
        }
        for (Index a = 0; a < atoms; ++a) {
            const Index image = operation.permutation[static_cast<std::size_t>(a)];
            if (image < 0 || image >= atoms) { inconsistent("invalid symmetry permutation"); }
            const std::array<Real, 3> source{g(0, a), g(1, a), g(2, a)};
            const auto rotated = apply(operation.matrix, source.data());
            for (Index d = 0; d < 3; ++d) {
                const Real difference = g(d, image) - rotated[static_cast<std::size_t>(d)];
                if (!math::is_finite(difference)) { numerical("Nonfinite gradient symmetry defect"); }
                defect = std::max(defect, Real(math::abs(difference)));
            }
        }
    }
    return defect;
}

namespace {

// The steps of docs/design/gradients.md, "Hartree-Fock gradient (part B)",
// each a function of the module's private namespace.

template <class R> struct SpinDensities {
    Matrix<R> alpha, beta;
};

// Spin densities of UHF-EQ-001 (RHF: P/2 each; ROHF: ROH-EQ-001).
template <class R> SpinDensities<R> spin_densities(const GradientProblem<R>& problem, Index k) {
    const auto& result = problem.result;
    SpinDensities<R> out{Matrix<R>(k, k), Matrix<R>(k, k)};
    switch (problem.method) {
    case scf::Method::rhf:
        if (result.unrestricted || result.restricted_open) { inconsistent("RHF result with spin densities"); }
        for (Index j = 0; j < k; ++j) {
            for (Index i = 0; i < k; ++i) { out.alpha(i, j) = out.beta(i, j) = result.density(i, j) / R(2); }
        }
        break;
    case scf::Method::uhf:
        if (!result.unrestricted) { inconsistent("UHF result without spin densities"); }
        out.alpha = result.unrestricted->density_alpha.clone();
        out.beta = result.unrestricted->density_beta.clone();
        break;
    case scf::Method::rohf:
        if (!result.restricted_open) { inconsistent("ROHF result without spin densities"); }
        out.alpha = result.restricted_open->density_alpha.clone();
        out.beta = result.restricted_open->density_beta.clone();
        break;
    default:
        inconsistent("unknown method");
    }
    if (out.alpha.rows() != k || out.beta.rows() != k) { inconsistent("spin density shape"); }
    return out;
}

// Step 4, gap gate: the overlap reduction of the SCF recomputed in the same
// type, the dropped count and the retained/dropped gap with its gate
// (GRD-AS-002), evaluated before any derivative integral.
template <class R>
scf::Orthogonalization<R> overlap_reduction(const GradientProblem<R>& problem, Index k,
                                            GradientDiagnostics<R>& diagnostics) {
    const R epsilon = scalar_traits<R>::epsilon();
    auto reduction = scf::reduce_overlap<R>(problem.integrals.overlap, problem.overlap_cutoff, 0);
    const Index rank = reduction.retained.columns();
    const Index dropped = k - rank;
    if (rank != problem.result.coefficients.columns() || reduction.dropped.columns() != dropped) {
        inconsistent("the retained overlap count differs from the SCF");
    }
    diagnostics.dropped_overlap_modes = dropped;
    diagnostics.overlap_gap_gate = R(64) * epsilon * std::max(R(1), reduction.spectrum(k - 1));
    diagnostics.torque_rule = dropped == 0 || problem.kind == basis::FunctionKind::spherical;
    if (dropped > 0) {
        const R gap = reduction.spectrum(dropped) - reduction.spectrum(dropped - 1);
        diagnostics.overlap_gap = gap;
        if (!(gap >= diagnostics.overlap_gap_gate)) {
            numerical("The gap " + format_decimal(gap) + " between the retained and the dropped overlap "
                      "eigenvalues is below its gate " + format_decimal(diagnostics.overlap_gap_gate) +
                      "; the retained space is not resolved in " + std::string(scalar_traits<R>::name) +
                      " (GRD-AS-002)");
        }
    }
    return reduction;
}

// Step 2: Omega = sum_sigma P^sigma F^sigma P^sigma (GRD-EQ-003),
// accumulated alpha then beta and triangle-averaged.
template <class R>
Matrix<R> energy_weighted_density(const SpinDensities<R>& densities, const scf::SpinFock<R>& fock, Index k) {
    Matrix<R> omega(k, k);
    const std::array<const Matrix<R>*, 2> spin_densities{&densities.alpha, &densities.beta};
    const std::array<const Matrix<R>*, 2> focks{&fock.alpha, &fock.beta};
    for (std::size_t s = 0; s < 2; ++s) {
        const auto fp = product<R>(focks[s]->view(), spin_densities[s]->view());
        linalg::multiply(Transpose::none, Transpose::none, R(1), spin_densities[s]->view(), fp.view(), R(1),
                         omega.view());
    }
    symmetrize(omega);
    return omega;
}

// GRD-EQ-001 from `system`.
template <class R> Matrix<R> nuclear_term(const system::Molecule<R>& molecule, Index atoms) {
    Matrix<R> out(3, atoms);
    const auto nuclear = system::nuclear_repulsion_gradient(molecule);
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) {
            out(d, a) = nuclear[static_cast<std::size_t>(a)][static_cast<std::size_t>(d)];
        }
    }
    return out;
}

template <class R> struct OneElectronTerms {
    Matrix<R> one_electron, overlap;
    // S^(A iota) (index d + 3 A), assembled only for the complement term.
    std::vector<Matrix<R>> overlap_derivatives;
};

// GRD-EQ-002 one-electron term and GRD-EQ-003 overlap term over the shell
// pairs i >= j, an off-diagonal pair twice (P, Omega, S^(A) and h^(A) are
// symmetric); with `assemble` the overlap derivative matrices as well.
template <class R>
OneElectronTerms<R> one_electron_terms(const GradientProblem<R>& problem, const Matrix<R>& omega, Index atoms,
                                       bool assemble) {
    const auto& molecule = problem.molecule;
    const auto& basis = problem.basis;
    const auto& density = problem.result.density;
    const basis::FunctionKind kind = problem.kind;
    const Index k = basis.function_count(kind);
    const auto shells = static_cast<Index>(basis.shells().size());
    OneElectronTerms<R> out{Matrix<R>(3, atoms), Matrix<R>(3, atoms), {}};
    if (assemble) {
        for (Index c = 0; c < 3 * atoms; ++c) { out.overlap_derivatives.emplace_back(k, k); }
    }
    const auto& shell_list = basis.shells();
    const auto atom_of = [&](Index shell) { return shell_list[static_cast<std::size_t>(shell)].atom_index; };
    for (Index i = 0; i < shells; ++i) {
        const Index fi = basis.first_function(i, kind), ni = shell_size(basis, i, kind);
        for (Index j = 0; j <= i; ++j) {
            const Index fj = basis.first_function(j, kind), nj = shell_size(basis, j, kind);
            const Index size = ni * nj;
            const auto block = integrals::one_electron_derivative_block(molecule, basis, i, j, kind);
            std::vector<std::vector<R>> centers;
            for (Index c = 0; c < atoms; ++c) {
                centers.push_back(integrals::attraction_center_derivative_block(molecule, basis, i, j, c, kind));
            }
            const R factor(i == j ? 1 : 2);
            const std::array<Index, 2> slot_atoms{atom_of(i), atom_of(j)};
            for (Index q = 0; q < nj; ++q) {
                for (Index p = 0; p < ni; ++p) {
                    const Index e = p + ni * q, mu = fi + p, nu = fj + q;
                    const R density_weight = factor * density(mu, nu);
                    const R omega_weight = factor * omega(mu, nu);
                    for (Index slot = 0; slot < 2; ++slot) {
                        const Index atom = slot_atoms[static_cast<std::size_t>(slot)];
                        for (Index d = 0; d < 3; ++d) {
                            const std::size_t at = static_cast<std::size_t>(e + size * (d + 3 * slot));
                            const R h = block.kinetic_energy[at] + block.nuclear_attraction[at];
                            out.one_electron(d, atom) += density_weight * h;
                            out.overlap(d, atom) -= omega_weight * block.overlap[at];
                            if (assemble) {
                                Matrix<R>& derivative = out.overlap_derivatives[static_cast<std::size_t>(d + 3 * atom)];
                                derivative(mu, nu) += block.overlap[at];
                                if (i != j) { derivative(nu, mu) += block.overlap[at]; }
                            }
                        }
                    }
                    for (Index c = 0; c < atoms; ++c) {
                        for (Index d = 0; d < 3; ++d) {
                            out.one_electron(d, c) +=
                                density_weight * centers[static_cast<std::size_t>(c)][static_cast<std::size_t>(e + size * d)];
                        }
                    }
                }
            }
        }
    }
    return out;
}

// GRD-EQ-002 two-electron term over the canonical shell quartets in the M2
// order, each block whole and weighted by its shell-level multiplicity,
// with the symmetrized two-particle weight
// Gamma = (P_mn P_lk - (1/2) sum_s (P^s_ml P^s_nk + P^s_mk P^s_nl)) / 2,
// which has the permutation symmetry of ERI-EQ-005.
template <class R>
Matrix<R> two_electron_term(const GradientProblem<R>& problem, const SpinDensities<R>& densities, Index atoms) {
    const auto& basis = problem.basis;
    const auto& density = problem.result.density;
    const auto& alpha = densities.alpha;
    const auto& beta = densities.beta;
    const basis::FunctionKind kind = problem.kind;
    const auto shells = static_cast<Index>(basis.shells().size());
    const auto& shell_list = basis.shells();
    const auto atom_of = [&](Index shell) { return shell_list[static_cast<std::size_t>(shell)].atom_index; };
    Matrix<R> out(3, atoms);
    for (Index i = 0; i < shells; ++i) {
        for (Index j = 0; j <= i; ++j) {
            const Index ij = i * (i + 1) / 2 + j;
            for (Index kk = 0; kk <= i; ++kk) {
                for (Index l = 0; l <= kk; ++l) {
                    const Index kl = kk * (kk + 1) / 2 + l;
                    if (kl > ij) { continue; }
                    const std::int64_t multiplicity = (i != j ? 2 : 1) * (kk != l ? 2 : 1) * (ij != kl ? 2 : 1);
                    const R weight_factor = math::from_integer<R>(multiplicity);
                    const std::array<Index, 4> quartet{i, j, kk, l};
                    std::array<Index, 4> first{}, count{}, slot_atoms{};
                    for (std::size_t s = 0; s < 4; ++s) {
                        first[s] = basis.first_function(quartet[s], kind);
                        count[s] = shell_size(basis, quartet[s], kind);
                        slot_atoms[s] = atom_of(quartet[s]);
                    }
                    const auto block = integrals::repulsion_derivative_block(basis, i, j, kk, l, kind);
                    const Index size = count[0] * count[1] * count[2] * count[3];
                    for (Index s4 = 0; s4 < count[3]; ++s4) {
                        for (Index s3 = 0; s3 < count[2]; ++s3) {
                            for (Index s2 = 0; s2 < count[1]; ++s2) {
                                for (Index s1 = 0; s1 < count[0]; ++s1) {
                                    const Index e = s1 + count[0] * (s2 + count[1] * (s3 + count[2] * s4));
                                    const Index m = first[0] + s1, n = first[1] + s2;
                                    const Index la = first[2] + s3, ka = first[3] + s4;
                                    const R coulomb = density(m, n) * density(la, ka);
                                    const R exchange_alpha = alpha(m, la) * alpha(n, ka) + alpha(m, ka) * alpha(n, la);
                                    const R exchange_beta = beta(m, la) * beta(n, ka) + beta(m, ka) * beta(n, la);
                                    const R exchange = exchange_alpha + exchange_beta;
                                    const R gamma = (coulomb - exchange / R(2)) / R(2);
                                    const R weight = weight_factor * gamma;
                                    for (Index slot = 0; slot < 4; ++slot) {
                                        const Index atom = slot_atoms[static_cast<std::size_t>(slot)];
                                        for (Index d = 0; d < 3; ++d) {
                                            out(d, atom) += weight * block[static_cast<std::size_t>(e + size * (d + 3 * slot))];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return out;
}

// GRD-EQ-004 over the dropped and retained overlap eigenvectors: the spin
// sum F^alpha P^alpha + F^beta P^beta projected as U_d^T (.) U_r, divided
// elementwise by s_j - s_j', contracted with U_d^T S^(A iota) U_r and doubled.
template <class R>
Matrix<R> complement_term(const SpinDensities<R>& densities, const scf::SpinFock<R>& fock,
                          const scf::Orthogonalization<R>& reduction,
                          const std::vector<Matrix<R>>& overlap_derivatives, Index atoms) {
    Matrix<R> out(3, atoms);
    const Index rank = reduction.retained.columns();
    const Index dropped = reduction.dropped.columns();
    if (dropped == 0) { return out; }
    Matrix<R> fp = product<R>(fock.alpha.view(), densities.alpha.view());
    linalg::multiply(Transpose::none, Transpose::none, R(1), fock.beta.view(), densities.beta.view(), R(1),
                     fp.view());
    const auto coupled = product<R>(fp.view(), reduction.retained.view());
    auto ratio = product<R>(reduction.dropped.view(), coupled.view(), Transpose::transpose);
    for (Index j = 0; j < rank; ++j) {
        for (Index jp = 0; jp < dropped; ++jp) {
            const R denominator = reduction.spectrum(dropped + j) - reduction.spectrum(jp);
            ratio(jp, j) = ratio(jp, j) / denominator;
        }
    }
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) {
            const Matrix<R>& derivative = overlap_derivatives[static_cast<std::size_t>(d + 3 * a)];
            const auto right = product<R>(derivative.view(), reduction.retained.view());
            const auto projected = product<R>(reduction.dropped.view(), right.view(), Transpose::transpose);
            R sum(0);
            for (Index j = 0; j < rank; ++j) {
                for (Index jp = 0; jp < dropped; ++jp) { sum += projected(jp, j) * ratio(jp, j); }
            }
            out(d, a) = R(2) * sum;
        }
    }
    return out;
}

// Step 5: the fixed order nuclear, one-electron, two-electron, overlap,
// complement (GRD-EQ-005), the finiteness checks and the term scale.
template <class R> void total_gradient(Gradient<R>& out, Index atoms) {
    require_finite_term(out.nuclear_repulsion, "nuclear repulsion");
    require_finite_term(out.one_electron, "one-electron");
    require_finite_term(out.two_electron, "two-electron");
    require_finite_term(out.overlap, "overlap");
    require_finite_term(out.truncation, "retained-space complement");
    if (!finite<R>(out.energy_weighted_density)) { numerical("The energy-weighted density is not finite"); }
    out.total = Matrix<R>(3, atoms);
    R scale(0);
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) {
            out.total(d, a) = out.nuclear_repulsion(d, a) + out.one_electron(d, a) + out.two_electron(d, a) +
                              out.overlap(d, a) + out.truncation(d, a);
            for (const auto* term : {&out.nuclear_repulsion, &out.one_electron, &out.two_electron, &out.overlap,
                                     &out.truncation}) {
                scale = std::max(scale, R(math::abs((*term)(d, a))));
            }
        }
    }
    require_finite_term(out.total, "total");
    out.diagnostics.term_scale = scale;
    out.diagnostics.symmetry_gate = gradient_symmetry_gate<R>(scale);
}

// Diagnostics (GRD-EQ-006 and GRD-EQ-007): net force and net torque about
// the centroid with their warnings, the complement warning, and the
// covariance defect of the group of the problem.
template <class R> void diagnose(const GradientProblem<R>& problem, Gradient<R>& out, Index atoms) {
    auto& diagnostics = out.diagnostics;
    const auto& molecule = problem.molecule;
    std::array<R, 3> centroid{R(0), R(0), R(0)};
    for (const auto& nucleus : molecule.nuclei()) {
        for (std::size_t d = 0; d < 3; ++d) { centroid[d] += nucleus.position[d]; }
    }
    const R count = math::from_integer<R>(atoms);
    for (auto& x : centroid) { x /= count; }
    R extent(0);
    diagnostics.net_force = {R(0), R(0), R(0)};
    diagnostics.net_torque = {R(0), R(0), R(0)};
    for (Index a = 0; a < atoms; ++a) {
        const auto& position = molecule.nuclei()[static_cast<std::size_t>(a)].position;
        std::array<R, 3> r{};
        for (std::size_t d = 0; d < 3; ++d) { r[d] = position[d] - centroid[d]; }
        const R length = math::sqrt(R(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]));
        extent = std::max(extent, length);
        for (Index d = 0; d < 3; ++d) { diagnostics.net_force[static_cast<std::size_t>(d)] += out.total(d, a); }
        diagnostics.net_torque[0] += r[1] * out.total(2, a) - r[2] * out.total(1, a);
        diagnostics.net_torque[1] += r[2] * out.total(0, a) - r[0] * out.total(2, a);
        diagnostics.net_torque[2] += r[0] * out.total(1, a) - r[1] * out.total(0, a);
    }
    const auto largest = [](const std::array<R, 3>& v) -> R {
        return std::max({R(math::abs(v[0])), R(math::abs(v[1])), R(math::abs(v[2]))});
    };
    const R gate = diagnostics.symmetry_gate;
    if (largest(diagnostics.net_force) > gate) {
        out.warnings.push_back("The net force " + format_decimal(largest(diagnostics.net_force)) +
                               " hartree/bohr exceeds the gate " + format_decimal(gate) + " (GRD-EQ-006)");
    }
    // The torque sum rule holds at exact stationarity (GRD-AS-001); the
    // evaluated formula carries a torque first order in the SCF residual
    // (accuracy note of the derivation). The gate is
    // tau_sym max(1, extent) + 16 r with r the residual of the accepted SCF
    // iteration; the residual part is not scaled by the extent (clarified in
    // implementation, M5 part B, B6).
    const R residual = problem.result.history.empty() ? R(0) : problem.result.history.back().max_residual;
    const R torque_gate = gate * std::max(R(1), extent) + R(16) * residual;
    if (diagnostics.torque_rule && largest(diagnostics.net_torque) > torque_gate) {
        out.warnings.push_back("The net torque " + format_decimal(largest(diagnostics.net_torque)) +
                               " hartree exceeds the gate " + format_decimal(torque_gate) + " (GRD-EQ-006)");
    }
    bool complement = false;
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) { complement = complement || out.truncation(d, a) != R(0); }
    }
    if (complement) {
        out.warnings.push_back("The retained-space complement term (GRD-EQ-004) is nonzero: " +
                               std::to_string(diagnostics.dropped_overlap_modes) + " overlap modes dropped");
    }
    if (problem.group != nullptr) {
        const R defect = symmetry_defect<R>(out.total, *problem.group);
        diagnostics.symmetry_defect = defect;
        if (problem.enforce_symmetry && defect > gate) {
            numerical("The gradient symmetry defect " + format_decimal(defect) + " hartree/bohr exceeds the gate " +
                      format_decimal(gate) + " of the group " + problem.group->name + " (GRD-EQ-007)");
        }
    }
}

} // namespace

template <RealScalar Real> Gradient<Real> hf_gradient(const GradientProblem<Real>& problem) {
    using basis::FunctionKind;
    const FunctionKind kind = problem.kind;
    if (kind != FunctionKind::cartesian && kind != FunctionKind::spherical) {
        inconsistent("a gradient needs one function kind");
    }
    const Index k = problem.basis.function_count(kind);
    const auto atoms = static_cast<Index>(problem.molecule.nuclei().size());
    const auto& result = problem.result;
    if (problem.integrals.overlap.rows() != k || result.density.rows() != k ||
        result.density.columns() != k || atoms <= 0) {
        inconsistent("basis, integrals and determinant disagree");
    }
    const SpinDensities<Real> densities = spin_densities(problem, k);
    // Step 1: the physical spin Fock matrices (RHF: one Fock; ROHF: the two
    // spin Focks, not the Roothaan operator).
    const auto fock = scf::spin_fock<Real>(problem.integrals, problem.method, densities.alpha.view(),
                                           densities.beta.view(), true);
    Gradient<Real> out;
    const auto reduction = overlap_reduction(problem, k, out.diagnostics);
    const bool truncated = out.diagnostics.dropped_overlap_modes > 0;
    Matrix<Real> omega = energy_weighted_density(densities, fock, k);
    // Step 3: the terms; step 4: the complement term.
    out.nuclear_repulsion = nuclear_term(problem.molecule, atoms);
    auto one = one_electron_terms(problem, omega, atoms, truncated);
    out.one_electron = std::move(one.one_electron);
    out.overlap = std::move(one.overlap);
    out.two_electron = two_electron_term(problem, densities, atoms);
    out.truncation = complement_term(densities, fock, reduction, one.overlap_derivatives, atoms);
    out.energy_weighted_density = std::move(omega);
    total_gradient(out, atoms);
    diagnose(problem, out, atoms);
    return out;
}

#define MAHOQC_INSTANTIATE_SCF_GRADIENT(Real)                                                      \
    template Gradient<Real> hf_gradient<Real>(const GradientProblem<Real>&);                       \
    template Real symmetry_defect<Real>(const Matrix<Real>&, const symmetry::PointGroup<Real>&);   \
    template Real gradient_symmetry_gate<Real>(const Real&);                                     \
    template std::vector<symmetry::Operation<Real>> covariance_operations<Real>(const symmetry::PointGroup<Real>&, Index)
MAHOQC_INSTANTIATE_SCF_GRADIENT(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_SCF_GRADIENT(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_SCF_GRADIENT(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_SCF_GRADIENT(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_SCF_GRADIENT

} // namespace mahoqc::scf_gradient

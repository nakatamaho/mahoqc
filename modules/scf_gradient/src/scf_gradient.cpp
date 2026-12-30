// Analytic Hartree-Fock gradients, docs/design/gradients.md, "Hartree-Fock
// gradient (part B)" and "Clarified in implementation, M5 part B", and in the
// same loop those with the weights of a correlation energy,
// docs/design/mp2-gradients.md, "Contraction and gradient (part C)". The
// correlation parts have accumulators of their own, so that they cannot change
// a bit of the reference.
#include "contraction.hpp"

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
Real covariance_gate(const Real& rounding, const Real& response_residual, int times) {
    return rounding + Real(times) * response_residual;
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

Index of(const std::vector<Index>& list, Index i) { return list[static_cast<std::size_t>(i)]; }

std::vector<Index> first_functions(const std::vector<Index>& sizes) {
    std::vector<Index> first;
    Index next = 0;
    for (const Index size : sizes) {
        first.push_back(next);
        next += size;
    }
    return first;
}

using detail::BlockSource;
using detail::Determinant;
using detail::SpinDensities;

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

// Step 4: the overlap reduction of the SCF recomputed in the same type.
template <class R>
scf::Orthogonalization<R> overlap_reduction(const GradientProblem<R>& problem, Index k) {
    auto reduction = scf::reduce_overlap<R>(problem.integrals.overlap, problem.overlap_cutoff, 0);
    const Index rank = reduction.retained.columns();
    if (rank != problem.result.coefficients.columns() || reduction.dropped.columns() != k - rank) {
        inconsistent("the retained overlap count differs from the SCF");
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

// The weights of the correlation parts for the loop.
template <class R> struct Correlation {
    const CorrelationWeights<R>& given;
    Matrix<R> density; // D^alpha + D^beta
};

template <class R> struct OneElectronTerms {
    Matrix<R> one_electron, overlap;
    Matrix<R> correlated_one_electron, correlated_overlap; // empty without weights
    // S^(A iota) (index d + 3 A), assembled only for the complement term.
    std::vector<Matrix<R>> overlap_derivatives;
};

// GRD-EQ-002 one-electron term and GRD-EQ-003 overlap term over the shell
// pairs i >= j, an off-diagonal pair twice (P, Omega, S^(A) and h^(A) are
// symmetric); with `assemble` the overlap derivative matrices as well. With
// weights the same two terms of RSP-EQ-020 with D and Omega_c.
template <class R>
OneElectronTerms<R> one_electron_terms(const Matrix<R>& density, const BlockSource<R>& source,
                                       const Matrix<R>& omega, Index atoms, bool assemble,
                                       const Correlation<R>* correlation) {
    const Index k = density.rows();
    const std::vector<Index> first = first_functions(source.sizes);
    const Index shells = std::ssize(source.sizes);
    OneElectronTerms<R> out{Matrix<R>(3, atoms), Matrix<R>(3, atoms), {}, {}, {}};
    if (correlation != nullptr) {
        out.correlated_one_electron = Matrix<R>(3, atoms);
        out.correlated_overlap = Matrix<R>(3, atoms);
    }
    if (assemble) {
        for (Index c = 0; c < 3 * atoms; ++c) { out.overlap_derivatives.emplace_back(k, k); }
    }
    for (Index i = 0; i < shells; ++i) {
        const Index fi = of(first, i), ni = of(source.sizes, i);
        for (Index j = 0; j <= i; ++j) {
            const Index fj = of(first, j), nj = of(source.sizes, j);
            const Index size = ni * nj;
            const auto block = source.one_electron(i, j);
            std::vector<std::vector<R>> centers;
            for (Index c = 0; c < atoms; ++c) { centers.push_back(source.attraction_center(i, j, c)); }
            const R factor(i == j ? 1 : 2);
            const std::array<Index, 2> slot_atoms{of(source.nuclei, i), of(source.nuclei, j)};
            for (Index q = 0; q < nj; ++q) {
                for (Index p = 0; p < ni; ++p) {
                    const Index e = p + ni * q, mu = fi + p, nu = fj + q;
                    const R density_weight = factor * density(mu, nu);
                    const R omega_weight = factor * omega(mu, nu);
                    R relaxed_weight(0), correlated_omega_weight(0);
                    if (correlation != nullptr) {
                        relaxed_weight = factor * correlation->density(mu, nu);
                        correlated_omega_weight = factor * correlation->given.energy_weighted(mu, nu);
                    }
                    for (Index slot = 0; slot < 2; ++slot) {
                        const Index atom = slot_atoms[static_cast<std::size_t>(slot)];
                        for (Index d = 0; d < 3; ++d) {
                            const std::size_t at = static_cast<std::size_t>(e + size * (d + 3 * slot));
                            const R h = block.kinetic_energy[at] + block.nuclear_attraction[at];
                            out.one_electron(d, atom) += density_weight * h;
                            out.overlap(d, atom) -= omega_weight * block.overlap[at];
                            if (correlation != nullptr) {
                                out.correlated_one_electron(d, atom) += relaxed_weight * h;
                                out.correlated_overlap(d, atom) -= correlated_omega_weight * block.overlap[at];
                            }
                            if (assemble) {
                                Matrix<R>& derivative = out.overlap_derivatives[static_cast<std::size_t>(d + 3 * atom)];
                                derivative(mu, nu) += block.overlap[at];
                                if (i != j) { derivative(nu, mu) += block.overlap[at]; }
                            }
                        }
                    }
                    for (Index c = 0; c < atoms; ++c) {
                        for (Index d = 0; d < 3; ++d) {
                            const R& center = centers[static_cast<std::size_t>(c)][static_cast<std::size_t>(e + size * d)];
                            out.one_electron(d, c) += density_weight * center;
                            if (correlation != nullptr) { out.correlated_one_electron(d, c) += relaxed_weight * center; }
                        }
                    }
                }
            }
        }
    }
    return out;
}

// The part of RSP-EQ-021 with one D. No product of two D occurs.
template <class R>
R separable_weight(const Matrix<R>& density, const SpinDensities<R>& densities, const Correlation<R>& correlation,
                   Index m, Index n, Index la, Index ka) {
    const Matrix<R>& relaxed = correlation.density;
    const R coulomb = relaxed(m, n) * density(la, ka) + density(m, n) * relaxed(la, ka);
    R exchange(0);
    const auto add = [&](ConstMatrixView<R> d, const Matrix<R>& p) {
        exchange += (d(m, la) * p(n, ka) + p(m, la) * d(n, ka)) + (d(m, ka) * p(n, la) + p(m, ka) * d(n, la));
    };
    add(correlation.given.density_alpha, densities.alpha);
    add(correlation.given.density_beta, densities.beta);
    return (coulomb - exchange / R(2)) / R(2);
}

// GRD-EQ-002 two-electron term over the canonical shell quartets in the M2
// order, each block whole and weighted by its shell-level multiplicity,
// with the symmetrized two-particle weight
// Gamma = (P_mn P_lk - (1/2) sum_s (P^s_ml P^s_nk + P^s_mk P^s_nl)) / 2,
// which has the permutation symmetry of ERI-EQ-005. With weights the
// correlation part of RSP-EQ-021 and, if there is a stream, RSP-EQ-022, by
// RSP-EQ-025 with the same blocks.
template <class R> struct TwoElectronTerms {
    Matrix<R> reference, separable, nonseparable; // the last two empty without weights
};
template <class R>
TwoElectronTerms<R> two_electron_terms(const Matrix<R>& density, const SpinDensities<R>& densities,
                                       const BlockSource<R>& source, Index atoms,
                                       const Correlation<R>* correlation) {
    const auto& alpha = densities.alpha;
    const auto& beta = densities.beta;
    const std::vector<Index> first_function = first_functions(source.sizes);
    const Index shells = std::ssize(source.sizes);
    const PairStream<R>* const pairs = correlation != nullptr ? correlation->given.pairs : nullptr;
    TwoElectronTerms<R> terms{Matrix<R>(3, atoms), {}, {}};
    Matrix<R>& out = terms.reference;
    if (correlation != nullptr) {
        terms.separable = Matrix<R>(3, atoms);
        terms.nonseparable = Matrix<R>(3, atoms);
    }
    Index widest = 0;
    for (Index i = 0; i < shells; ++i) {
        // The buffer of a pair (i, j), for the largest j: counted in the plan of the caller.
        const Index ni = of(source.sizes, i), upto = of(first_function, i) + ni;
        widest = std::max(widest, ni);
        linalg::Vector<R> buffer;
        if (pairs != nullptr) {
            pairs->begin(i);
            buffer = linalg::Vector<R>(ni * widest * upto * upto);
        }
        for (Index j = 0; j <= i; ++j) {
            const Index nj = of(source.sizes, j);
            if (pairs != nullptr) {
                pairs->fill(j, std::span<R>(buffer.data(), static_cast<std::size_t>(ni * nj * upto * upto)));
            }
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
                        first[s] = of(first_function, quartet[s]);
                        count[s] = of(source.sizes, quartet[s]);
                        slot_atoms[s] = of(source.nuclei, quartet[s]);
                    }
                    const auto block = source.repulsion(i, j, kk, l);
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
                                    const auto add = [&](Matrix<R>& term, const R& w) {
                                        for (Index slot = 0; slot < 4; ++slot) {
                                            const Index atom = slot_atoms[static_cast<std::size_t>(slot)];
                                            for (Index d = 0; d < 3; ++d) {
                                                term(d, atom) += w * block[static_cast<std::size_t>(e + size * (d + 3 * slot))];
                                            }
                                        }
                                    };
                                    add(out, weight);
                                    if (correlation == nullptr) { continue; }
                                    add(terms.separable,
                                        weight_factor * separable_weight(density, densities, *correlation, m, n, la, ka));
                                    if (pairs != nullptr) {
                                        add(terms.nonseparable, weight_factor * buffer(s1 + ni * (s2 + nj * (la + upto * ka))));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return terms;
}

// The sum of GRD-EQ-004 and of the last term of RSP-EQ-020 over the dropped and retained overlap
// eigenvectors: `coupling`, F P or M_c, projected as U_d^T (.) U_r, divided elementwise by
// s_j - s_j' and contracted with U_d^T S^(A iota) U_r. `twice`: the factor of GRD-EQ-004.
template <class R>
Matrix<R> complement_term(ConstMatrixView<R> coupling, bool twice, const scf::Orthogonalization<R>& reduction,
                          const std::vector<Matrix<R>>& overlap_derivatives, Index atoms) {
    Matrix<R> out(3, atoms);
    const Index rank = reduction.retained.columns();
    const Index dropped = reduction.dropped.columns();
    if (dropped == 0) { return out; }
    const auto coupled = product<R>(coupling, reduction.retained.view());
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
            out(d, a) = twice ? R(R(2) * sum) : sum;
        }
    }
    return out;
}

// F^alpha P^alpha + F^beta P^beta.
template <class R> Matrix<R> reference_coupling(const SpinDensities<R>& densities, const scf::SpinFock<R>& fock) {
    Matrix<R> fp = product<R>(fock.alpha.view(), densities.alpha.view());
    linalg::multiply(Transpose::none, Transpose::none, R(1), fock.beta.view(), densities.beta.view(), R(1),
                     fp.view());
    return fp;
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

// Diagnostics (GRD-EQ-006): net force and net torque about the centroid with
// their warnings and the complement warning. `out` is the gradient of the
// reference or the correlated one, `complement` whether a component of its
// complement term is nonzero, `residual` what the torque is linear in, `method` the name of the
// correlated one.
template <class R, class Result>
void diagnose(const Determinant<R>& determinant, Result& out, bool complement, const R& residual, Index atoms,
              std::string_view method = {}) {
    constexpr bool correlated = std::is_same_v<Result, CorrelatedGradient<R>>;
    auto& diagnostics = out.diagnostics;
    const auto& molecule = determinant.molecule;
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
    // Sums of finite components can leave the range, and a NaN would pass every
    // comparison below.
    for (std::size_t d = 0; correlated && d < 3; ++d) {
        if (!math::is_finite(diagnostics.net_force[d]) || !math::is_finite(diagnostics.net_torque[d])) {
            numerical("The " + std::string(method) + " net force or torque of the gradient is not finite");
        }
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
    // implementation, M5 part B, B6). With correlation the residual of the
    // response equation is added to r (RSP-EQ-125).
    const R torque_gate = gate * std::max(R(1), extent) + R(16) * residual;
    if (diagnostics.torque_rule && largest(diagnostics.net_torque) > torque_gate) {
        out.warnings.push_back("The net torque " + format_decimal(largest(diagnostics.net_torque)) +
                               " hartree exceeds the gate " + format_decimal(torque_gate) + " (GRD-EQ-006)");
    }
    if (complement) {
        out.warnings.push_back("The retained-space complement term (GRD-EQ-004) is nonzero: " +
                               std::to_string(diagnostics.dropped_overlap_modes) + " overlap modes dropped");
    }
}

// The covariance defect (GRD-EQ-007) of the group of the problem with its gate. It
// follows the diagnostics of the reference and of the total, so that a number
// that is not finite is refused first.
template <class R, class Result>
void check_covariance(const Determinant<R>& determinant, Result& out, const R& gate) {
    if (determinant.group != nullptr) {
        const R defect = symmetry_defect<R>(out.total, *determinant.group);
        out.diagnostics.symmetry_defect = defect;
        if (determinant.enforce_symmetry && defect > gate) {
            numerical("The gradient symmetry defect " + format_decimal(defect) + " hartree/bohr exceeds the gate " +
                      format_decimal(gate) + " of the group " + determinant.group->name + " (GRD-EQ-007)");
        }
    }
}

// Whether a component is nonzero.
template <class R> bool nonzero(const Matrix<R>& term) {
    for (Index a = 0; a < term.columns(); ++a) {
        for (Index d = 0; d < term.rows(); ++d) {
            if (term(d, a) != R(0)) { return true; }
        }
    }
    return false;
}

// The weights and terms of the correlation, each named as in the reference, the
// sum of all ten terms in the order of the design, and its scale.
template <class R> void correlated_total(CorrelatedGradient<R>& out, const CorrelationWeights<R>& weights, Index atoms) {
    const auto require = [&](bool valid, const char* name) {
        if (!valid) {
            numerical("The " + std::string(weights.method) + ' ' + name + " term of the gradient is not finite");
        }
    };
    // A product of matrices may leave out a factor that is exactly zero, and
    // with it an element of M_c that is not finite.
    require(finite<R>(weights.density_alpha) && finite<R>(weights.density_beta) && finite<R>(out.one_electron),
            "one-electron");
    require(finite<R>(out.two_electron_separable), "separable two-electron");
    require(finite<R>(out.two_electron_nonseparable), "nonseparable two-electron");
    require(finite<R>(weights.energy_weighted) && finite<R>(out.overlap), "overlap");
    require((!weights.truncation || finite<R>(*weights.truncation)) && finite<R>(out.truncation),
            "retained-space complement");
    const Gradient<R>& r = out.reference;
    out.total = Matrix<R>(3, atoms);
    R scale = r.diagnostics.term_scale;
    for (Index a = 0; a < atoms; ++a) {
        for (Index d = 0; d < 3; ++d) {
            out.total(d, a) = r.nuclear_repulsion(d, a) + r.one_electron(d, a) + r.two_electron(d, a) +
                              r.overlap(d, a) + r.truncation(d, a) + out.one_electron(d, a) +
                              out.two_electron_separable(d, a) + out.two_electron_nonseparable(d, a) +
                              out.overlap(d, a) + out.truncation(d, a);
            for (const auto* term : {&out.one_electron, &out.two_electron_separable, &out.two_electron_nonseparable,
                                     &out.overlap, &out.truncation}) {
                scale = std::max(scale, R(math::abs((*term)(d, a))));
            }
        }
    }
    require(finite<R>(out.total), "total");
    out.diagnostics.term_scale = scale;
    out.diagnostics.symmetry_gate = gradient_symmetry_gate<R>(scale);
}

} // namespace

namespace detail {
template <RealScalar R>
BlockSource<R> kernels(const system::Molecule<R>& molecule, const basis::BasisSet<R>& basis,
                       basis::FunctionKind kind) {
    BlockSource<R> source;
    for (Index i = 0; i < static_cast<Index>(basis.shells().size()); ++i) {
        source.sizes.push_back(shell_size(basis, i, kind));
        source.nuclei.push_back(basis.shells()[static_cast<std::size_t>(i)].atom_index);
    }
    source.one_electron = [&molecule, &basis, kind](Index i, Index j) {
        return integrals::one_electron_derivative_block(molecule, basis, i, j, kind);
    };
    source.attraction_center = [&molecule, &basis, kind](Index i, Index j, Index c) {
        return integrals::attraction_center_derivative_block(molecule, basis, i, j, c, kind);
    };
    source.repulsion = [&basis, kind](Index i, Index j, Index k, Index l) {
        return integrals::repulsion_derivative_block(basis, i, j, k, l, kind);
    };
    return source;
}

template <RealScalar R>
void check_weights(const CorrelationWeights<R>& weights, std::span<const Index> sizes, Index k) {
    const auto square = [&](ConstMatrixView<R> m) { return m.rows() == k && m.columns() == k; };
    if (weights.reduction == nullptr) { inconsistent("no overlap reduction for the correlation weights"); }
    const scf::Orthogonalization<R>& reduction = *weights.reduction;
    const Index rank = reduction.retained.columns(), dropped = reduction.dropped.columns();
    if (reduction.spectrum.size() != k || reduction.retained.rows() != k || rank < 1 || rank > k ||
        dropped != k - rank || (dropped > 0 && reduction.dropped.rows() != k)) {
        inconsistent("shape of the overlap reduction");
    }
    if (!square(weights.density_alpha) || !square(weights.density_beta) || !square(weights.energy_weighted) ||
        (weights.truncation && !square(*weights.truncation))) {
        inconsistent("shape of the correlation weights");
    }
    // The loop reads one triangle of the pairs of shells, once for both. A number
    // that is not finite is refused with its term.
    const auto symmetric = [&](ConstMatrixView<R> m) {
        for (Index j = 0; j < k; ++j) {
            for (Index i = 0; i < j; ++i) {
                if (m(i, j) != m(j, i) && math::is_finite(m(i, j)) && math::is_finite(m(j, i))) { return false; }
            }
        }
        return true;
    };
    if (!symmetric(weights.density_alpha) || !symmetric(weights.density_beta) || !symmetric(weights.energy_weighted)) {
        inconsistent("correlation weights that are not symmetric");
    }
    for (Index i = 1; i < k; ++i) {
        // A number that is not finite is refused with the gap.
        if (reduction.spectrum(i) < reduction.spectrum(i - 1)) { inconsistent("order of the overlap eigenvalues"); }
    }
    if (weights.truncation.has_value() != (dropped > 0)) {
        inconsistent("the matrix of the dropped modes is missing or superfluous");
    }
    if (!math::is_finite(weights.response_residual) || weights.response_residual < R(0)) {
        inconsistent("residual of the response equation");
    }
    if (!math::is_finite(weights.amplitude_residuals) || weights.amplitude_residuals < R(0)) {
        inconsistent("residuals of the amplitudes and multipliers");
    }
    const PairStream<R>* const pairs = weights.pairs;
    if (pairs != nullptr && (!pairs->begin || !pairs->fill || !std::ranges::equal(pairs->sizes, sizes))) {
        inconsistent("a pair density without the shells of the basis");
    }
}

template <RealScalar R>
GradientDiagnostics<R> overlap_gap(const scf::Orthogonalization<R>& reduction, basis::FunctionKind kind) {
    const R epsilon = scalar_traits<R>::epsilon();
    const Index dropped = reduction.dropped.columns();
    // The difference of the outer eigenvalues is the largest one that is divided by; an infinite
    // one would make a term vanish.
    const Index last = reduction.spectrum.size() - 1;
    bool usable = math::is_finite(R(reduction.spectrum(last) - reduction.spectrum(0))) &&
                  finite<R>(reduction.retained) && finite<R>(reduction.dropped);
    for (Index i = 0; i <= last; ++i) { usable = usable && math::is_finite(reduction.spectrum(i)); }
    if (!usable) { numerical("The overlap reduction is not finite"); }
    GradientDiagnostics<R> diagnostics;
    diagnostics.dropped_overlap_modes = dropped;
    diagnostics.overlap_gap_gate = R(64) * epsilon * std::max(R(1), reduction.spectrum(last));
    diagnostics.torque_rule = dropped == 0 || kind == basis::FunctionKind::spherical;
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
    return diagnostics;
}

template <RealScalar R>
CorrelatedGradient<R> contract(const Determinant<R>& determinant, const BlockSource<R>& source,
                               const GradientDiagnostics<R>& start, const CorrelationWeights<R>* weights) {
    const auto& [molecule, density, densities, fock, reduction, kind, residual, group, enforce] = determinant;
    const Index k = density.rows();
    const auto atoms = static_cast<Index>(molecule.nuclei().size());
    const bool truncated = start.dropped_overlap_modes > 0;
    std::optional<Correlation<R>> correlation;
    if (weights != nullptr) {
        correlation.emplace(Correlation<R>{*weights, Matrix<R>(k, k)});
        for (Index j = 0; j < k; ++j) {
            for (Index i = 0; i < k; ++i) {
                correlation->density(i, j) = weights->density_alpha(i, j) + weights->density_beta(i, j);
            }
        }
    }
    const Correlation<R>* const given = correlation ? &*correlation : nullptr;

    CorrelatedGradient<R> result;
    Gradient<R>& out = result.reference;
    out.diagnostics = start;
    Matrix<R> omega = energy_weighted_density(densities, fock, k);
    // Step 3: the terms; step 4: the complement term.
    out.nuclear_repulsion = nuclear_term(molecule, atoms);
    auto one = one_electron_terms(density, source, omega, atoms, truncated, given);
    out.one_electron = std::move(one.one_electron);
    out.overlap = std::move(one.overlap);
    auto two = two_electron_terms(density, densities, source, atoms, given);
    out.two_electron = std::move(two.reference);
    const Matrix<R> coupling = truncated ? reference_coupling(densities, fock) : Matrix<R>();
    out.truncation = complement_term<R>(coupling, true, reduction, one.overlap_derivatives, atoms);
    out.energy_weighted_density = std::move(omega);
    total_gradient(out, atoms);
    if (weights != nullptr) {
        result.diagnostics = start;
        result.one_electron = std::move(one.correlated_one_electron);
        result.overlap = std::move(one.correlated_overlap);
        result.two_electron_separable = std::move(two.separable);
        result.two_electron_nonseparable = std::move(two.nonseparable);
        const Matrix<R> none;
        result.truncation = complement_term<R>(weights->truncation ? *weights->truncation : none.view(), false,
                                               reduction, one.overlap_derivatives, atoms);
        correlated_total(result, *weights, atoms);
    }
    const bool complement = nonzero(out.truncation);
    diagnose(determinant, out, complement, residual, atoms);
    if (weights != nullptr) {
        diagnose(determinant, result, complement || nonzero(result.truncation),
                 R(residual + weights->response_residual + weights->amplitude_residuals), atoms, weights->method);
    }
    check_covariance(determinant, out, out.diagnostics.symmetry_gate);
    if (weights != nullptr) {
        result.covariance_gate = covariance_gate<R>(result.diagnostics.symmetry_gate, weights->response_residual);
        check_covariance(determinant, result, result.covariance_gate);
    }
    return result;
}
} // namespace detail

namespace {
// What both public functions demand of a problem; returns the number of functions.
template <class R> Index check_problem(const GradientProblem<R>& problem) {
    using basis::FunctionKind;
    const FunctionKind kind = problem.kind;
    if (kind != FunctionKind::cartesian && kind != FunctionKind::spherical) {
        inconsistent("a gradient needs one function kind");
    }
    const Index k = problem.basis.function_count(kind);
    const auto& result = problem.result;
    if (problem.integrals.overlap.rows() != k || result.density.rows() != k || result.density.columns() != k ||
        problem.molecule.nuclei().empty()) {
        inconsistent("basis, integrals and determinant disagree");
    }
    return k;
}

// Step 1: the physical spin Fock matrices (RHF: one Fock; ROHF: the two
// spin Focks, not the Roothaan operator).
template <class R> scf::SpinFock<R> fock_matrices(const GradientProblem<R>& problem, const SpinDensities<R>& densities) {
    return scf::spin_fock<R>(problem.integrals, problem.method, densities.alpha.view(), densities.beta.view(), true);
}

template <class R>
CorrelatedGradient<R> evaluate(const GradientProblem<R>& problem, const SpinDensities<R>& densities,
                               const scf::SpinFock<R>& fock, const scf::Orthogonalization<R>& reduction,
                               const GradientDiagnostics<R>& start, const CorrelationWeights<R>* weights) {
    const auto& history = problem.result.history;
    const Determinant<R> determinant{problem.molecule,
                                     problem.result.density,
                                     densities,
                                     fock,
                                     reduction,
                                     problem.kind,
                                     history.empty() ? R(0) : history.back().max_residual,
                                     problem.group,
                                     problem.enforce_symmetry};
    return detail::contract<R>(determinant, detail::kernels<R>(problem.molecule, problem.basis, problem.kind), start,
                               weights);
}
} // namespace

template <RealScalar Real> Gradient<Real> hf_gradient(const GradientProblem<Real>& problem) {
    const Index k = check_problem(problem);
    const SpinDensities<Real> densities = spin_densities(problem, k);
    const auto fock = fock_matrices(problem, densities);
    const auto reduction = overlap_reduction(problem, k);
    const auto start = detail::overlap_gap(reduction, problem.kind);
    return std::move(evaluate<Real>(problem, densities, fock, reduction, start, nullptr).reference);
}

template <RealScalar Real>
CorrelatedGradient<Real> correlated_gradient(const GradientProblem<Real>& problem,
                                             const CorrelationWeights<Real>& weights) {
    const Index k = check_problem(problem);
    const SpinDensities<Real> densities = spin_densities(problem, k);
    std::vector<Index> sizes;
    for (Index i = 0; i < static_cast<Index>(problem.basis.shells().size()); ++i) {
        sizes.push_back(shell_size(problem.basis, i, problem.kind));
        const Index atom = problem.basis.shells()[static_cast<std::size_t>(i)].atom_index;
        if (atom < 0 || atom >= std::ssize(problem.molecule.nuclei())) { inconsistent("a shell without its nucleus"); }
    }
    detail::check_weights<Real>(weights, sizes, k);
    // A NaN would pass the gate of the torque.
    const auto& history = problem.result.history;
    if (!history.empty() && (!math::is_finite(history.back().max_residual) || history.back().max_residual < Real(0))) {
        inconsistent("residual of the last SCF iteration");
    }
    const scf::Orthogonalization<Real>& reduction = *weights.reduction;
    if (reduction.retained.columns() != problem.result.coefficients.columns()) {
        inconsistent("the retained overlap count differs from the SCF");
    }
    const auto start = detail::overlap_gap(reduction, problem.kind);
    return evaluate<Real>(problem, densities, fock_matrices(problem, densities), reduction, start, &weights);
}

#define MAHOQC_INSTANTIATE_SCF_GRADIENT(Real)                                                      \
    template Gradient<Real> hf_gradient<Real>(const GradientProblem<Real>&);                       \
    template Real symmetry_defect<Real>(const Matrix<Real>&, const symmetry::PointGroup<Real>&);   \
    template Real gradient_symmetry_gate<Real>(const Real&);                                     \
    template Real covariance_gate<Real>(const Real&, const Real&, int);                          \
    template std::vector<symmetry::Operation<Real>> covariance_operations<Real>(const symmetry::PointGroup<Real>&, Index); \
    template CorrelatedGradient<Real> correlated_gradient<Real>(const GradientProblem<Real>&,      \
                                                                const CorrelationWeights<Real>&);  \
    template detail::BlockSource<Real> detail::kernels<Real>(                                      \
        const system::Molecule<Real>&, const basis::BasisSet<Real>&, basis::FunctionKind);         \
    template void detail::check_weights<Real>(const CorrelationWeights<Real>&, std::span<const Index>, Index); \
    template GradientDiagnostics<Real> detail::overlap_gap<Real>(const scf::Orthogonalization<Real>&, \
                                                                 basis::FunctionKind);             \
    template CorrelatedGradient<Real> detail::contract<Real>(                                      \
        const detail::Determinant<Real>&, const detail::BlockSource<Real>&,                        \
        const GradientDiagnostics<Real>&, const CorrelationWeights<Real>*)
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

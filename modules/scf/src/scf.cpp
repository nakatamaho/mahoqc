#include "corrected_frame.hpp"
#include "diis.hpp"
#include "solve_detail.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/scf/extrapolation.hpp"

#include "mahoqc/linalg/thin_svd.hpp"
#include <map>
#include <tuple>
#include <algorithm>
#include <deque>
#include <limits>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::scf {
namespace {
using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::Transpose;
using linalg::Vector;
constexpr auto normal = Transpose::none;
constexpr auto transposed = Transpose::transpose;

[[noreturn]] void invalid(const std::string& message, const std::string& location = {}) {
    throw Error(ErrorKind::invalid_input, message, location);
}

[[noreturn]] void numerical(const std::string& stage) {
    throw Error(ErrorKind::numerical_failure, "SCF " + stage);
}

template <class R> bool positive(const R& x) { return math::is_finite(x) && x > R(0); }

template <class R> Matrix<R> product(ConstMatrixView<R> a, ConstMatrixView<R> b,
                                     Transpose ta = normal, Transpose tb = normal,
                                     R scale = R(1)) {
    Matrix<R> result(ta == normal ? a.rows() : a.columns(),
                     tb == normal ? b.columns() : b.rows());
    linalg::multiply(ta, tb, scale, a, b, R(0), result.view());
    return result;
}

template <class R> void symmetrize(Matrix<R>& a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = j + 1; i < a.rows(); ++i) {
            a(i, j) = a(j, i) = a(i, j) / R(2) + a(j, i) / R(2);
        }
    }
}

template <class R> Matrix<R> project(ConstMatrixView<R> x, ConstMatrixView<R> a) {
    auto ax = product<R>(a, x);
    auto result = product<R>(x, ax, transposed);
    symmetrize(result);
    return result;
}

template <class R> bool finite(ConstMatrixView<R> a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) {
            if (!math::is_finite(a(i, j))) { return false; }
        }
    }
    return true;
}

template <class R> Vector<R> eigen(Matrix<R>& a, const std::string& stage) {
    if (!finite<R>(a)) { numerical(stage + ": nonfinite operator"); }
    Vector<R> values(a.rows());
    try {
        linalg::symmetric_eigen(a.view(), values.view());
    } catch (const Error& error) {
        if (error.kind() != ErrorKind::numerical_failure) { throw; }
        numerical(stage + ": " + error.what());
    }
    if (!finite<R>(a)) { numerical(stage + ": nonfinite eigenvectors"); }
    return values;
}

template <class R> bool metric_ok(ConstMatrixView<R> c, ConstMatrixView<R> sc, const R& limit) {
    const auto gram = product<R>(c, sc, transposed);
    for (Index j = 0; j < gram.columns(); ++j) {
        for (Index i = 0; i < gram.rows(); ++i) {
            const R defect = gram(i, j) - R(i == j ? 1 : 0);
            if (!math::is_finite(defect) || math::abs(defect) > limit) { return false; }
        }
    }
    return true;
}

} // namespace

template <RealScalar R>
Orthogonalization<R> reduce_overlap(ConstMatrixView<R> s, const R& cutoff, Index occupied,
                                    std::optional<Index> reference_rank) {
    const Index k = s.rows();
    if (k <= 0 || s.columns() != k || !positive(cutoff) || occupied < 0) {
        invalid("Invalid overlap reduction dimensions or cutoff", "basis");
    }
    const R epsilon = scalar_traits<R>::epsilon();
    const R metric_limit = R(8) * math::sqrt(epsilon);
    Matrix<R> u(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            if (s(i, j) != s(j, i)) { numerical("overlap reduction: asymmetric overlap"); }
            u(i, j) = s(i, j);
        }
    }
    auto values = eigen(u, "overlap reduction");
    if (values(0) < -R(64) * epsilon * std::max(R(1), values(k - 1))) {
        numerical("overlap reduction: materially negative eigenvalue");
    }
    Index start = 0;
    while (start < k && values(start) < cutoff) { ++start; }
    const Index rank = k - start;
    // GRD-AS-002: compare before the initial-basis occupancy check, even at rank zero.
    if (reference_rank && rank != *reference_rank) {
        throw Error(ErrorKind::numerical_failure,
                  "The retained overlap rank changed from " + std::to_string(*reference_rank) + " (" +
                  std::to_string(k - *reference_rank) + " dropped) at the first evaluation to " +
                  std::to_string(rank) + " (" + std::to_string(start) +
                  " dropped); the energy surface is discontinuous there (GRD-AS-002)");
    }
    if (rank == 0 || occupied > rank) {
        invalid("Retained overlap rank " + std::to_string(rank) +
                "; required count " + std::to_string(std::max(Index(1), occupied)), "basis");
    }
    // SCF-EQ-002.
    Matrix<R> x(k, rank), retained(k, rank);
    for (Index j = 0; j < rank; ++j) {
        const R root = math::sqrt(values(start + j));
        for (Index i = 0; i < k; ++i) {
            retained(i, j) = u(i, start + j);
            x(i, j) = retained(i, j) / root;
        }
    }
    Matrix<R> dropped(k, start);
    for (Index j = 0; j < start; ++j) {
        for (Index i = 0; i < k; ++i) { dropped(i, j) = u(i, j); }
    }
    {
        const auto sx = product<R>(s, x);
        if (!metric_ok<R>(x, sx, metric_limit)) { numerical("overlap reduction: metric loss"); }
    }
    // SCF-EQ-006: spectrum, rank and retained space stay as they are.
    const auto limit = linalg::metric_limit<R>(values, rank);
    if (!limit) {
        numerical("overlap reduction: the retained overlap is too ill-conditioned for a metric test "
                  "in this scalar type");
    }
    x = detail::corrected_frame<R>(s, std::move(x), *limit);
    return {std::move(x), std::move(retained), std::move(values), std::move(dropped)};
}

template <RealScalar R> std::optional<R> metric_limit(const ScfResult<R>& r) {
    const Index k = r.coefficients.rows(), n = r.coefficients.columns();
    const auto& values = r.overlap_eigenvalues;
    if (n < 1 || n > k || values.size() != k || !positive(r.cutoff) || !(values(k - n) >= r.cutoff) ||
        (n < k && !(values(k - n - 1) < r.cutoff))) {
        return std::nullopt;
    }
    return linalg::metric_limit<R>(values, n);
}

namespace {
#include "blocked.hpp"

template <class R> Matrix<R> restart_coordinates(const Matrix<R>& c, Index occupied,
                                                  const Orthogonalization<R>& ortho,
                                                  ConstMatrixView<R> s, const R& limit) {
    if (c.rows() != s.rows() || c.columns() != occupied || !finite<R>(c)) {
        invalid("Invalid starting occupied orbitals", "method.guess");
    }
    // SCF-EQ-104: an ordinary product would lose the coordinates of weak orbitals.
    const auto sc = linalg::multiply_accurate<R>(s, c);
    if (!metric_ok<R>(c, sc, limit)) {
        invalid("Starting occupied orbitals fail the overlap metric check", "method.guess");
    }
    const auto coordinates = product<R>(ortho.retained, c, transposed);
    const auto image = product<R>(ortho.retained, coordinates);
    for (Index j = 0; j < occupied; ++j) {
        R scale(0), defect(0), norm(0);
        for (Index i = 0; i < c.rows(); ++i) { scale = std::max(scale, math::abs(c(i, j))); }
        for (Index i = 0; i < c.rows(); ++i) {
            const R delta = image(i, j) / scale - c(i, j) / scale;
            const R entry = c(i, j) / scale;
            defect += delta * delta;
            norm += entry * entry;
        }
        const R relative = math::sqrt(R(defect / norm));
        if (!math::is_finite(relative) || relative > limit) {
            invalid("Starting occupied orbitals are outside the retained span", "method.guess");
        }
    }
    auto result = product<R>(ortho.x, sc, transposed);
    if (!finite<R>(result)) { invalid("Nonfinite starting coordinates", "method.guess"); }
    return result;
}

} // namespace

namespace detail {

namespace {

// DII-EQ-002: the common scaling of the errors, the Gram matrix and the trial Fock.
template <class R> std::optional<Matrix<R>> extrapolate_fock(const std::deque<Pair<R>>& pairs,
                                                             const R& epsilon, const R& affine_limit) {
    const auto count = static_cast<Index>(pairs.size());
    const Index rank = pairs.back().error.rows();
    const Index columns = pairs.back().error.columns();
    R scale(0);
    for (const auto& pair : pairs) {
        for (Index j = 0; j < columns; ++j) {
            for (Index i = 0; i < rank; ++i) {
                scale = std::max(scale, math::abs(pair.error(i, j)));
            }
        }
    }
    if (scale == R(0)) { return std::nullopt; }
    // Each quotient is formed once; it enters `count` products.
    std::vector<Matrix<R>> scaled;
    for (const auto& pair : pairs) {
        auto& quotients = scaled.emplace_back(rank, columns);
        for (Index j = 0; j < columns; ++j) {
            for (Index i = 0; i < rank; ++i) { quotients(i, j) = pair.error(i, j) / scale; }
        }
    }
    Matrix<R> gram(count, count);
    for (Index m = 0; m < count; ++m) {
        for (Index n = 0; n <= m; ++n) {
            R value(0);
            for (Index j = 0; j < columns; ++j) {
                for (Index i = 0; i < rank; ++i) {
                    value += scaled[static_cast<std::size_t>(m)](i, j) * scaled[static_cast<std::size_t>(n)](i, j);
                }
            }
            gram(m, n) = gram(n, m) = value;
        }
    }
    const Extrapolation<R> solved = extrapolate<R>(gram, R(64) * epsilon, affine_limit);
    if (solved.status != ExtrapolationStatus::accepted) { return std::nullopt; }
    Matrix<R> result(rank, columns);
    for (Index m = 0; m < count; ++m) {
        const auto& fock = pairs[static_cast<std::size_t>(m)].fock;
        for (Index j = 0; j < columns; ++j) {
            for (Index i = j % rank; i < rank; ++i) { result(i, j) += solved.coefficients(m) * fock(i, j); }
        }
    }
    for (Index j = 0; j < columns; ++j) {
        const Index local = j % rank, offset = j - local;
        for (Index i = local + 1; i < rank; ++i) { result(local, offset + i) = result(i, j); }
    }
    if (!finite<R>(result)) { return std::nullopt; }
    return result;
}

} // namespace

template <class R> Index history_limit(const R& residual, const R& threshold) {
    const R gate = math::convert<R>(default_options<Binary64>().orbital_gradient);
    return threshold < gate && residual < gate ? largest_extrapolation<R>()
                                               : largest_extrapolation<Binary64>();
}

template <class R>
Matrix<R> trial_fock(std::deque<Pair<R>>& pairs, Pair<R> current, Index most, const R& epsilon,
                     const R& metric_limit, Iteration<R>& row) {
    pairs.push_back(std::move(current));
    while (std::ssize(pairs) > most) { pairs.pop_front(); ++row.diis_evicted; }
    while (pairs.size() > 1) {
        if (auto trial = extrapolate_fock(pairs, epsilon, metric_limit)) {
            row.diis_vectors = static_cast<Index>(pairs.size());
            return std::move(*trial);
        }
        pairs.pop_front();
        ++row.diis_pruned;
    }
    row.diis_vectors = 1;
    return pairs.back().fock.clone();
}

} // namespace detail

namespace {
// SCF-EQ-001, RHF-EQ-001 and UHF-EQ-001/003.
template <class R> Matrix<R> physical(const ScfProblem<R>& problem, const Matrix<R>& h,
                                      const Matrix<R>& p, R& one, R& two,
                                      const Matrix<R>& alpha, const Matrix<R>& beta, Matrix<R>& fb,
                                      bool spin_resolved, const Matrix<R>& open, Matrix<R>& b,
                                      bool compensate) {
    // SCF-EQ-001. Limit accumulation before small overlap modes magnify
    // the AO error. Keep the original M3 sum when symmetry is disabled.
    const auto add = [compensate](R& sum, R& error, const R& term) {
        if (!compensate) {
            sum += term;
            return;
        }
        const R corrected = term - error;
        const R next = sum + corrected;
        error = (next - sum) - corrected;
        sum = next;
    };
    const Index k = h.rows();
    Matrix<R> f(k, k);
    const auto integral = [&](Index i, Index j, Index l, Index m) -> const R& {
        return problem.eri[static_cast<std::size_t>(i + k * (j + k * (l + k * m)))];
    };
    for (Index j = 0; j < k; ++j) {
        for (Index i = j; i < k; ++i) {
            R coulomb(0), exchange(0), exchange_beta(0), exchange_open(0);
            R direct_error(0), exchange_error(0), beta_error(0), open_error(0);
            for (Index m = 0; m < k; ++m) {
                for (Index l = 0; l < k; ++l) {
                    add(coulomb, direct_error, p(l, m) * integral(i, j, l, m));
                    const R& exchange_integral = integral(i, l, j, m);
                    add(exchange, exchange_error,
                        (spin_resolved ? alpha(l, m) : p(l, m)) * exchange_integral);
                    if (spin_resolved) add(exchange_beta, beta_error, beta(l, m) * exchange_integral);
                    if (b.rows()) add(exchange_open, open_error, open(l, m) * exchange_integral);
                }
            }
            if (b.rows()) { b(i, j) = b(j, i) = exchange_open; }
            const R g = coulomb - (spin_resolved ? exchange : R(exchange / R(2)));
            f(i, j) = f(j, i) = h(i, j) + g;
            const R multiplicity(i == j ? 1 : 2);
            const R weight = multiplicity * p(i, j);
            one += weight * h(i, j);
            if (spin_resolved) {
                const R gb = coulomb - exchange_beta;
                fb(i, j) = fb(j, i) = h(i, j) + gb;
                two += multiplicity * (alpha(i, j) * g + beta(i, j) * gb) / R(2);
            } else {
                two += weight * g / R(2);
            }
        }
    }
    return f;
}

// A sum with the rounding errors of its additions carried along. Each error is exact for a
// rounding to nearest, whichever operand is larger.
template <class R> class CompensatedSum {
  public:
    void add(const R& term) {
        const R next = sum_ + term;
        const R part = next - sum_;
        const R rest = next - part;
        const R lost_sum = sum_ - rest;
        const R lost_term = term - part;
        const R lost = lost_sum + lost_term;
        error_ = error_ + lost;
        sum_ = next;
    }
    void add(const CompensatedSum& other) {
        add(other.sum_);
        add(other.error_);
    }
    R value() const { return sum_ + error_; }

  private:
    R sum_{0}, error_{0};
};

// SCF-EQ-001, RHF-EQ-001 and UHF-EQ-001/003 with the two-electron parts from the caller.
// `p` is the total density; without spin resolution `alpha` and `beta` are not used.
template <class R> struct GivenTwoElectron {
    Matrix<R> f;
    R one, two, total;
};
template <class R>
GivenTwoElectron<R> physical_from_function(const ScfProblem<R>& problem, const Matrix<R>& h,
                                           const Matrix<R>& p, const Matrix<R>& alpha,
                                           const Matrix<R>& beta, Matrix<R>& fb,
                                           bool spin_resolved) {
    const Index k = h.rows();
    Matrix<R> half;
    if (!spin_resolved) {
        half = Matrix<R>(k, k);
        for (Index j = 0; j < k; ++j) {
            for (Index i = 0; i < k; ++i) { half(i, j) = p(i, j) / R(2); }
        }
    }
    const TwoElectronPart<R> g =
        problem.two_electron(spin_resolved ? alpha : half, spin_resolved ? beta : half);
    for (const Matrix<R>* part : {&g.alpha, &g.beta}) {
        if (part->rows() != k || part->columns() != k) {
            invalid("The two-electron function returned a matrix of a wrong size");
        }
        for (Index j = 0; j < k; ++j) {
            for (Index i = j; i < k; ++i) {
                if (!math::is_finite((*part)(i, j)) || (*part)(i, j) != (*part)(j, i)) {
                    invalid("The two-electron function returned a matrix that is not finite and symmetric");
                }
            }
        }
    }
    Matrix<R> f(k, k);
    CompensatedSum<R> one, two, total;
    for (Index j = 0; j < k; ++j) {
        for (Index i = j; i < k; ++i) {
            const R multiplicity(i == j ? 1 : 2);
            const R weight = multiplicity * p(i, j);
            f(i, j) = f(j, i) = h(i, j) + g.alpha(i, j);
            one.add(R(weight * h(i, j)));
            if (spin_resolved) {
                fb(i, j) = fb(j, i) = h(i, j) + g.beta(i, j);
                const R half_weight = multiplicity / R(2);
                two.add(R(half_weight * alpha(i, j) * g.alpha(i, j)));
                two.add(R(half_weight * beta(i, j) * g.beta(i, j)));
            } else {
                two.add(R(weight * g.alpha(i, j) / R(2)));
            }
        }
    }
    total.add(one);
    total.add(two);
    total.add(problem.nuclear_repulsion);
    return {std::move(f), one.value(), two.value(), total.value()};
}

template <class R> void refuse_function(const ScfProblem<R>& p, const std::string& name) {
    if (p.two_electron) {
        invalid(name + " needs the ERI array and does not take a two-electron function");
    }
}

template <class R> void validate_shape(const ScfProblem<R>& p, Index k) {
    Index size = 1;
    for (const Index extent : p.eri_shape) {
        if (extent != k) { invalid("Invalid ERI shape"); }
        if (size > std::numeric_limits<Index>::max() / k) { invalid("ERI size overflow"); }
        size *= k;
    }
    if (!std::cmp_equal(p.eri.size(), size)) { invalid("Invalid ERI size"); }
}

template <class R> void validate(const ScfProblem<R>& p, const ScfOptions<R>& o) {
    const Index k = p.overlap.rows();
    if (k <= 0 || p.n_beta < 0 || p.n_alpha < p.n_beta || !math::is_finite(p.nuclear_repulsion) ||
        (o.method == Method::rhf && p.n_alpha != p.n_beta) ||
        (o.method != Method::rhf && o.method != Method::uhf && o.method != Method::rohf) ||
        o.max_iterations < 2 || !positive(o.overlap_eigenvalue) ||
        !positive(o.energy_change) || !positive(o.orbital_gradient)) {
        if (o.method == Method::rohf) { invalid("Invalid ROHF problem or options"); }
        invalid(o.method == Method::uhf ? "Invalid UHF problem or options" : "Invalid RHF problem or options");
    }
    for (const auto a : {p.overlap, p.kinetic, p.attraction}) {
        if (a.rows() != k || a.columns() != k) { invalid("Invalid one-electron matrix shape"); }
    }
    if (p.two_electron) {
        if (!p.eri.empty() || p.eri_shape != std::array<Index, 4>{}) {
            invalid("Exactly one of the ERI array and the two-electron function must be given");
        }
        if (o.method == Method::rohf) { refuse_function(p, "ROHF"); }
    } else {
        validate_shape(p, k);
    }
    for (const auto a : {p.overlap, p.kinetic, p.attraction}) {
        for (Index j = 0; j < k; ++j) {
            for (Index i = j; i < k; ++i) {
                if (!math::is_finite(a(i, j)) || a(i, j) != a(j, i)) {
                    invalid("One-electron matrices must be finite and symmetric");
                }
            }
        }
    }
    if (p.two_electron) { return; }
    const auto integral = [&](Index i, Index j, Index l, Index m) -> const R& {
        return p.eri[static_cast<std::size_t>(i + k * (j + k * (l + k * m)))];
    };
    for (Index m = 0; m < k; ++m) {
        for (Index l = 0; l < k; ++l) {
            for (Index j = 0; j < k; ++j) {
                for (Index i = 0; i < k; ++i) {
                    const auto& v = integral(i, j, l, m);
                    if (!math::is_finite(v) || v != integral(j, i, l, m) ||
                        v != integral(l, m, i, j)) { invalid("ERIs must be finite and symmetric"); }
                }
            }
        }
    }
}
} // namespace

template <RealScalar Real>
SpinFock<Real> spin_fock(const ScfProblem<Real>& p, Method method, ConstMatrixView<Real> alpha,
                         ConstMatrixView<Real> beta, bool compensated) {
    refuse_function(p, "spin_fock");
    const Index k = p.overlap.rows();
    ScfOptions<Real> options = default_options<Real>();
    options.method = method;
    ScfProblem<Real> checked = p;
    checked.n_alpha = checked.n_beta = 0;
    validate(checked, options);
    for (const auto a : {alpha, beta}) {
        if (a.rows() != k || a.columns() != k || !finite<Real>(a)) {
            invalid("Invalid spin density for the Fock build");
        }
    }
    Matrix<Real> h(k, k), pa(k, k), pb(k, k), total(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            pa(i, j) = alpha(i, j);
            pb(i, j) = beta(i, j);
            total(i, j) = alpha(i, j) + beta(i, j);
            h(i, j) = p.kinetic(i, j) + p.attraction(i, j);
        }
    }
    const bool spin_resolved = method != Method::rhf;
    Real one(0), two(0);
    Matrix<Real> fb = spin_resolved ? Matrix<Real>(k, k) : Matrix<Real>();
    // No ROHF open-shell exchange operator: only the physical spin Focks.
    Matrix<Real> open_density, open_exchange;
    Matrix<Real> fa = physical(p, h, total, one, two, pa, pb, fb, spin_resolved, open_density,
                               open_exchange, compensated);
    if (!spin_resolved) { fb = fa.clone(); }
    if (!finite<Real>(fa) || !finite<Real>(fb) || !math::is_finite(one) || !math::is_finite(two)) {
        numerical("Fock build: nonfinite physical Fock or energy");
    }
    return {std::move(fa), std::move(fb), one, two};
}

template <RealScalar Real>
TwoElectronPart<Real> two_electron_part(const ScfProblem<Real>& p, Method method,
                                        ConstMatrixView<Real> alpha, ConstMatrixView<Real> beta,
                                        bool compensated) {
    refuse_function(p, "two_electron_part");
    const Index k = p.overlap.rows();
    if (k <= 0) { invalid("Invalid one-electron matrix shape"); }
    validate_shape(p, k);
    for (const auto a : {alpha, beta}) {
        if (a.rows() != k || a.columns() != k) { invalid("Invalid spin density for the Fock build"); }
    }
    // physical() with h = 0; its energies are not used.
    Matrix<Real> h(k, k), pa(k, k), pb(k, k), total(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            pa(i, j) = alpha(i, j);
            pb(i, j) = beta(i, j);
            total(i, j) = alpha(i, j) + beta(i, j);
        }
    }
    const bool spin_resolved = method != Method::rhf;
    Real one(0), two(0);
    Matrix<Real> gb = spin_resolved ? Matrix<Real>(k, k) : Matrix<Real>();
    Matrix<Real> open_density, open_exchange;
    Matrix<Real> ga = physical(p, h, total, one, two, pa, pb, gb, spin_resolved, open_density,
                               open_exchange, compensated);
    if (!spin_resolved) { gb = ga.clone(); }
    return {std::move(ga), std::move(gb)};
}

template <RealScalar Real> ScfOptions<Real> default_options() {
    const Real epsilon = scalar_traits<Real>::epsilon();
    const auto power = [&](int numerator, int denominator) -> Real {
        return math::exp(Real((Real(numerator) / Real(denominator)) * math::log(epsilon)));
    };
    return {Method::rhf, Real(64) * epsilon, Real(16) * power(4, 5), Real(8) * power(3, 4), 200};
}

template <RealScalar Real>
ScfResult<Real> detail::solve_with_trial_eigen(const ScfProblem<Real>& p, const ScfOptions<Real>& o,
                                              const std::function<ScfGuess<Real>()>& guess,
                                              TrialEigen<Real> trial_eigen) {
    validate(p, o);
    const Real epsilon = scalar_traits<Real>::epsilon();
    const Real metric_limit = Real(8) * math::sqrt(epsilon);
    const Index k = p.overlap.rows(), occupied = p.n_alpha;
    auto ortho = reduce_overlap(p.overlap, o.overlap_eigenvalue, occupied);
    const Index rank = ortho.x.columns();
    const auto* symmetry = o.prepare ? &o.prepare(ortho.x) : nullptr;
    const auto& x = ortho.x;
    Labels labels;
    bool ambiguous = false;
    const bool uhf = o.method == Method::uhf, rohf = o.method == Method::rohf;
    const bool spin_resolved = uhf || rohf;
    const std::size_t blocks = uhf ? 2 : 1;
    const std::array<Index, 2> counts{occupied, p.n_beta};
    if (symmetry) {
        if (x.rows() != k || x.columns() != rank) invalid("Invalid symmetry frame dimensions");
        const auto sx = product<Real>(p.overlap, x);
        if (!metric_ok<Real>(x, sx, metric_limit))
            invalid("Invalid symmetry frame");
        validate_blocks(*symmetry, rank, o.method, counts);
    }
    std::array<Matrix<Real>, 2> orbitals;
    if (guess) {
        const auto start = guess();
        if (start.beta.has_value() != uhf) { invalid("Invalid starting spin blocks", "method.guess"); }
        orbitals[0] = restart_coordinates(start.occupied, occupied, ortho, p.overlap, metric_limit);
        if (uhf) { orbitals[1] = restart_coordinates(*start.beta, p.n_beta, ortho, p.overlap, metric_limit); }
        if (symmetry) {
            validate_blocks(*symmetry, rank, o.method, counts);
            for (std::size_t s = 0; s < blocks; ++s)
                check_start(*symmetry, orbitals[s], start.labels[s], rohf ? p.n_beta : 0);
            if (symmetry->fixed) {
                Allocation actual(symmetry->blocks.size());
                for (std::size_t s = 0; s < 2; ++s) {
                    const auto& source = start.labels[uhf ? s : 0];
                    for (Index j = 0; j < counts[s]; ++j)
                        ++actual[source[static_cast<std::size_t>(j)].species][s];
                }
                if (actual != symmetry->fixed.value())
                    invalid("Starting occupations differ from fixed counts", "method.guess");
            }
        }
    }
    Matrix<Real> h(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = j; i < k; ++i) { h(i, j) = h(j, i) = p.kinetic(i, j) + p.attraction(i, j); }
    }
    if (guess && symmetry) {
        const auto core = project<Real>(x, h);
        checked_operator(*symmetry, core, spectral(core), "restart core");
    }
    if (!guess) {
        orbitals[0] = project<Real>(x, h);
        if (symmetry) {
            blocked_step(*symmetry, orbitals, o.method, counts, 0, labels, ambiguous);
        } else {
            eigen(orbitals[0], "core guess eigensolve");
            if (uhf) { orbitals[1] = orbitals[0].clone(); }
        }
    }
    std::deque<detail::Pair<Real>> pairs;
    std::vector<Iteration<Real>> history;
    for (Index step = 1;; ++step) {
        const std::string stage = "iteration " + std::to_string(step);
        std::array<Matrix<Real>, 2> c, spin_density, d, f, projected;
        for (std::size_t s = 0; s < blocks; ++s) {
            const auto filled = orbitals[s].block(0, 0, rank, counts[s]);
            if (symmetry) check_projector<Real>(*symmetry, filled, nullptr, guess && step == 1);
            const Real weight(spin_resolved ? 1 : 2);
            c[s] = product<Real>(x, filled);
            spin_density[s] = product<Real>(c[s], c[s], normal, transposed, weight);
            symmetrize(spin_density[s]);
            d[s] = product<Real>(filled, filled, normal, transposed, weight);
            symmetrize(d[s]);
        }
        Matrix<Real> open, exchange_open;
        if (rohf) {
            // ROH-EQ-001: the same spatial frame supplies both spin blocks.
            const auto closed = orbitals[0].block(0, 0, rank, p.n_beta);
            if (symmetry) check_projector<Real>(*symmetry, closed, nullptr, guess && step == 1);
            const auto cc = product<Real>(x, closed);
            spin_density[1] = product<Real>(cc, cc, normal, transposed);
            symmetrize(spin_density[1]);
            const auto dc = product<Real>(closed, closed, normal, transposed);
            for (Index j = 0; j < rank; ++j) {
                for (Index i = j; i < rank; ++i) {
                    d[0](i, j) = d[0](j, i) = d[0](i, j) + (dc(i, j) + dc(j, i)) / Real(2);
                }
            }
            if (occupied != p.n_beta) {
                const ConstMatrixView<Real> co = c[0].block(0, p.n_beta, k, occupied - p.n_beta);
                open = product<Real>(co, co, normal, transposed);
                symmetrize(open);
                exchange_open = Matrix<Real>(k, k);
            }
        }
        auto density = spin_resolved ? Matrix<Real>(k, k) : std::move(spin_density[0]);
        if (spin_resolved) {
            f[1] = Matrix<Real>(k, k);
            for (Index j = 0; j < k; ++j) {
                for (Index i = 0; i < k; ++i) { density(i, j) = spin_density[0](i, j) + spin_density[1](i, j); }
            }
        }
        Real one(0), two(0);
        Real total(0);
        if (p.two_electron) {
            auto given = physical_from_function(p, h, density, spin_density[0], spin_density[1], f[1],
                                                spin_resolved);
            f[0] = std::move(given.f);
            one = given.one;
            two = given.two;
            total = given.total;
        } else {
            f[0] = physical(p, h, density, one, two, spin_density[0], spin_density[1], f[1],
                            spin_resolved, open, exchange_open, symmetry != nullptr);
            total = one + two + p.nuclear_repulsion;
        }
        if (!math::is_finite(total)) { numerical(stage + ": nonfinite physical Fock or energy"); }
        const Index columns = uhf ? 2 * rank : rank;
        Matrix<Real> error(rank, columns);
        Real residual(0);
        for (std::size_t s = 0; s < blocks; ++s) {
            projected[s] = project<Real>(x, f[s]);
            if (rohf) {
                // ROH-EQ-002 in retained coordinates: W = D / 2.
                const auto beta_fock = project<Real>(x, f[1]);
                if (symmetry) {
                    checked_operator(*symmetry, projected[0], spectral(projected[0]), stage);
                    checked_operator(*symmetry, beta_fock, spectral(beta_fock), stage);
                }
                if (!finite<Real>(f[1]) || !finite<Real>(beta_fock)) {
                    numerical(stage + ": nonfinite physical Fock or energy");
                }
                for (Index j = 0; j < rank; ++j) {
                    for (Index i = j; i < rank; ++i) {
                        projected[0](j, i) = projected[0](i, j) =
                            (projected[0](i, j) + beta_fock(i, j)) / Real(2);
                    }
                }
                if (exchange_open.rows()) {
                    const auto b = project<Real>(x, exchange_open);
                    const Matrix<Real> wb = product<Real>(d[0], b, normal, normal, Real(1) / Real(2));
                    for (Index j = 0; j < rank; ++j) {
                        for (Index i = j; i < rank; ++i) {
                            projected[0](j, i) = projected[0](i, j) =
                                projected[0](i, j) + (wb(i, j) + wb(j, i) - b(i, j));
                        }
                    }
                }
            }
            if (symmetry) checked_operator(*symmetry, projected[s], spectral(projected[s]), stage);
            const auto fd = product<Real>(projected[s], d[s]);
            if (!finite<Real>(f[s]) || !finite<Real>(projected[s])) {
                numerical(stage + ": nonfinite physical Fock or energy");
            }
            // SCF-EQ-004: the transpose of FD is DF for symmetric operands.
            for (Index j = 0; j < rank; ++j) {
                for (Index i = 0; i < rank; ++i) {
                    const Real value = fd(i, j) - fd(j, i);
                    if (!math::is_finite(value)) { numerical(stage + ": nonfinite residual"); }
                    error(i, j + static_cast<Index>(s) * rank) = value;
                    residual = std::max(residual, math::abs(value));
                }
            }
        }
        Iteration<Real> row{step, total, std::nullopt, residual};
        if (!history.empty()) {
            row.energy_change = Real(total - history.back().total_energy);
            if (!math::is_finite(*row.energy_change)) { numerical(stage + ": nonfinite energy change"); }
            // SCF-EQ-005.
            if (math::abs(*row.energy_change) < o.energy_change && residual < o.orbital_gradient) {
                history.push_back(row);
                std::array<Vector<Real>, 2> energies;
                std::array<Matrix<Real>, 2> coefficients;
                for (std::size_t s = 0; s < blocks; ++s) {
                    energies[s] = Vector<Real>(rank);
                    Matrix<Real> rotated(rank, rank);
                    const Index first = rohf ? p.n_beta : counts[s];
                    const Index second = counts[s];
                    if (symmetry) {
                        rotated = canonical(*symmetry, orbitals[s], projected[s], first, second,
                                            energies[s], labels[s], stage);
                    } else {
                        for (const auto& [start, count] :
                             {std::pair{Index(0), first}, std::pair{first, second - first},
                              std::pair{second, rank - second}}) {
                            if (count == 0) {
                                continue;
                            }
                            const auto block = orbitals[s].block(0, start, rank, count);
                            auto operator_block = project<Real>(block, projected[s]);
                            const Vector<Real> values =
                                eigen(operator_block, stage + " final in-class eigensolve");
                            const auto rotated_block = product<Real>(block, operator_block);
                            for (Index j = 0; j < count; ++j) {
                                energies[s](start + j) = values(j);
                                for (Index i = 0; i < rank; ++i) {
                                    rotated(i, start + j) = rotated_block(i, j);
                                }
                            }
                        }
                    }
                    coefficients[s] = product<Real>(x, rotated);
                    if (symmetry) {
                        const auto sc = linalg::multiply_accurate<Real>(p.overlap, coefficients[s]);
                        const auto limit = linalg::metric_limit<Real>(ortho.spectrum, rank);
                        if (!limit || !isometric<Real>(coefficients[s], sc, *limit))
                            numerical(stage + ": lifted orbital metric loss");
                    }
                    if (!finite<Real>(coefficients[s])) { numerical(stage + ": nonfinite final coefficients"); }
                }
                ScfResult<Real> result{total, one, two, p.nuclear_repulsion, std::move(coefficients[0]),
                    std::move(density), std::move(energies[0]), std::move(ortho.spectrum),
                    o.overlap_eigenvalue, occupied, p.n_beta, std::move(history)};
                if (uhf) {
                    // UHF-EQ-004, evaluated at the accepted determinant.
                    const Real ms = Real(occupied - p.n_beta) / Real(2);
                    const auto scb = product<Real>(p.overlap, c[1]);
                    const auto overlap = product<Real>(c[0], scb, transposed);
                    Real norm_squared(0);
                    for (Index j = 0; j < p.n_beta; ++j) {
                        for (Index i = 0; i < occupied; ++i) { norm_squared += overlap(i, j) * overlap(i, j); }
                    }
                    const Real spin = ms * (ms + Real(1)) + Real(p.n_beta) - norm_squared;
                    if (!math::is_finite(spin)) { numerical(stage + ": nonfinite spin diagnostic"); }
                    result.unrestricted.emplace(std::move(spin_density[0]), std::move(spin_density[1]),
                        std::move(coefficients[1]), std::move(energies[1]), spin);
                }
                if (rohf) {
                    // UHF-EQ-004 reduces exactly by nesting (no overlap subtraction).
                    const Real ms = Real(occupied - p.n_beta) / Real(2);
                    const Real spin = ms * (ms + Real(1));
                    result.restricted_open.emplace(std::move(spin_density[0]),
                                                   std::move(spin_density[1]), spin);
                }
                result.labels = std::move(labels);
                result.ambiguous_filling = ambiguous;
                return result;
            }
        }
        if (step == o.max_iterations) {
            throw Error(ErrorKind::not_converged, "SCF did not converge after " + std::to_string(step) +
                        " iterations: energy change " + format_decimal(*row.energy_change) +
                        " hartree, residual " + format_decimal(residual) + " hartree");
        }
        auto packed = uhf ? Matrix<Real>(rank, columns) : std::move(projected[0]);
        if (uhf) {
            for (Index j = 0; j < rank; ++j) {
                for (Index i = 0; i < rank; ++i) {
                    packed(i, j) = projected[0](i, j);
                    packed(i, j + rank) = projected[1](i, j);
                }
            }
        }
        auto trial = detail::trial_fock(pairs, {std::move(packed), std::move(error)},
                                        detail::history_limit(residual, o.orbital_gradient),
                                        epsilon, metric_limit, row);
        history.push_back(row);
        if (uhf) {
            for (std::size_t s = 0; s < blocks; ++s) {
                orbitals[s] = Matrix<Real>(rank, rank);
                for (Index j = 0; j < rank; ++j) {
                    for (Index i = 0; i < rank; ++i) { orbitals[s](i, j) = trial(i, j + static_cast<Index>(s) * rank); }
                }
            }
        } else {
            orbitals[0] = std::move(trial);
        }
        if (symmetry) {
            blocked_step(*symmetry, orbitals, o.method, counts, step, labels, ambiguous);
            continue;
        }
        for (std::size_t s = 0; s < blocks; ++s) {
            if (trial_eigen) { trial_eigen(orbitals[s], x); }
            else { eigen(orbitals[s], stage + " trial eigensolve"); }
        }
    }
}

template <RealScalar Real>
ScfResult<Real> solve(const ScfProblem<Real>& p, const ScfOptions<Real>& o,
                      const std::function<ScfGuess<Real>()>& guess) {
    return detail::solve_with_trial_eigen<Real>(p, o, guess, nullptr);
}

bool whole_copies(std::span<const SpeciesBlock> blocks, std::span<const OrbitalLabel> labels,
                  std::span<const Index> boundaries) {
    const Index n = std::ssize(labels);
    std::vector<std::pair<std::size_t, Index>> copies;
    std::vector<Index> count(blocks.size());
    for (Index j = 0; j < n;) {
        const auto [species, copy, row] = labels[static_cast<std::size_t>(j)];
        if (species >= blocks.size() || row != 0) { return false; }
        const SpeciesBlock& block = blocks[species];
        const Index d = block.dimension;
        if (d < 1 || d > n - j || (block.paired && d != 2) || copy < 0 || copy >= block.copies) {
            return false;
        }
        for (Index r = 1; r < d; ++r) {
            const OrbitalLabel& next = labels[static_cast<std::size_t>(j + r)];
            if (next.species != species || next.copy != copy || next.row != r) { return false; }
        }
        for (const Index b : boundaries) {
            if (j < b && b < j + d) { return false; }
        }
        copies.emplace_back(species, copy);
        ++count[species];
        j += d;
    }
    // Distinct numbers below the multiplicity, and as many as it: each occurs once.
    std::sort(copies.begin(), copies.end());
    if (std::adjacent_find(copies.begin(), copies.end()) != copies.end()) { return false; }
    for (std::size_t t = 0; t < blocks.size(); ++t) {
        if (count[t] != blocks[t].copies) { return false; }
    }
    return true;
}

template <RealScalar Real>
ClassRotation<Real> canonicalize(std::span<const SpeciesBlock> blocks, const Matrix<Real>& op,
                                 Index occupied, std::vector<OrbitalLabel> labels,
                                 const std::string& stage) {
    const Index n = op.rows();
    const auto fits = [&stage](bool ok) {
        if (!ok) {
            throw Error(ErrorKind::internal_error,
                        "SCF " + stage + ": inconsistent orbital labels");
        }
    };
    fits(op.columns() == n && occupied >= 0 && occupied <= n && labels.empty() == blocks.empty());
    const bool symmetric = !labels.empty();
    Blocking<Real> blocking;
    blocking.blocks.assign(blocks.begin(), blocks.end());
    if (!symmetric) { // one species of dimension one
        blocking.blocks.push_back({1, n, 0, false});
        for (Index j = 0; j < n; ++j) { labels.push_back({0, j, 0}); }
    }
    fits(std::ssize(labels) == n &&
         whole_copies(blocking.blocks, labels, std::array<Index, 1>{occupied}));
    ClassRotation<Real> result;
    result.energies = Vector<Real>(n);
    if (n == 0) { return result; }
    Matrix<Real> unit(n, n);
    for (Index j = 0; j < n; ++j) { unit(j, j) = Real(1); }
    try {
        result.rotation = canonical<Real>(blocking, unit, op, occupied, occupied, result.energies,
                                          labels, stage);
    } catch (const Error& error) { // some routines shared with solve() know no stage
        std::string_view detail(error.what());
        if (detail.find(stage) != std::string_view::npos) { throw; }
        if (detail.starts_with("SCF ")) { detail.remove_prefix(4); }
        throw Error(error.kind(), "SCF " + stage + ": " + std::string(detail), error.location());
    }
    if (symmetric) { result.labels = std::move(labels); }
    return result;
}

// Internal entry points are also linked by the DIIS unit tests.
#define MAHOQC_INSTANTIATE_DIIS(Real)                                                         \
    template Index detail::history_limit(const Real&, const Real&);                             \
    template Matrix<Real> detail::trial_fock(std::deque<detail::Pair<Real>>&, detail::Pair<Real>, \
                                             Index, const Real&, const Real&, Iteration<Real>&)
MAHOQC_INSTANTIATE_DIIS(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_DIIS(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_DIIS(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_DIIS(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_DIIS

#define MAHOQC_INSTANTIATE_TRIAL_EIGEN(Real)                                                    \
    template ScfResult<Real> detail::solve_with_trial_eigen<Real>(                               \
        const ScfProblem<Real>&, const ScfOptions<Real>&, const std::function<ScfGuess<Real>()>&, \
        detail::TrialEigen<Real>)
MAHOQC_INSTANTIATE_TRIAL_EIGEN(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_TRIAL_EIGEN(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_TRIAL_EIGEN(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_TRIAL_EIGEN(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_TRIAL_EIGEN

template Orthogonalization<Binary32> reduce_overlap<Binary32>(
    ConstMatrixView<Binary32>, const std::type_identity_t<Binary32>&, Index, std::optional<Index>);
template ScfOptions<Binary32> default_options<Binary32>();
template std::optional<Binary32> metric_limit<Binary32>(const ScfResult<Binary32>&);
template ClassRotation<Binary32> canonicalize<Binary32>(
    std::span<const SpeciesBlock>, const Matrix<Binary32>&, Index,
    std::vector<OrbitalLabel>, const std::string&);
template SpinFock<Binary32> spin_fock<Binary32>(const ScfProblem<Binary32>&, Method, ConstMatrixView<Binary32>,
    ConstMatrixView<Binary32>, bool);
template TwoElectronPart<Binary32> two_electron_part<Binary32>(const ScfProblem<Binary32>&, Method, ConstMatrixView<Binary32>,
    ConstMatrixView<Binary32>, bool);
template ScfResult<Binary32> solve(const ScfProblem<Binary32>&, const ScfOptions<Binary32>&,
                                   const std::function<ScfGuess<Binary32>()>&);
template Orthogonalization<Binary64> reduce_overlap<Binary64>(
    ConstMatrixView<Binary64>, const std::type_identity_t<Binary64>&, Index, std::optional<Index>);
template ScfOptions<Binary64> default_options<Binary64>();
template std::optional<Binary64> metric_limit<Binary64>(const ScfResult<Binary64>&);
template ClassRotation<Binary64> canonicalize<Binary64>(
    std::span<const SpeciesBlock>, const Matrix<Binary64>&, Index,
    std::vector<OrbitalLabel>, const std::string&);
template SpinFock<Binary64> spin_fock<Binary64>(const ScfProblem<Binary64>&, Method, ConstMatrixView<Binary64>,
    ConstMatrixView<Binary64>, bool);
template TwoElectronPart<Binary64> two_electron_part<Binary64>(const ScfProblem<Binary64>&, Method, ConstMatrixView<Binary64>,
    ConstMatrixView<Binary64>, bool);
template ScfResult<Binary64> solve(const ScfProblem<Binary64>&, const ScfOptions<Binary64>&,
                                   const std::function<ScfGuess<Binary64>()>&);
#if defined(MAHOQC_ENABLE_BINARY128)
template Orthogonalization<Binary128> reduce_overlap<Binary128>(
    ConstMatrixView<Binary128>, const std::type_identity_t<Binary128>&, Index, std::optional<Index>);
template ScfOptions<Binary128> default_options<Binary128>();
template std::optional<Binary128> metric_limit<Binary128>(const ScfResult<Binary128>&);
template ClassRotation<Binary128> canonicalize<Binary128>(
    std::span<const SpeciesBlock>, const Matrix<Binary128>&, Index,
    std::vector<OrbitalLabel>, const std::string&);
template SpinFock<Binary128> spin_fock<Binary128>(const ScfProblem<Binary128>&, Method, ConstMatrixView<Binary128>,
    ConstMatrixView<Binary128>, bool);
template TwoElectronPart<Binary128> two_electron_part<Binary128>(const ScfProblem<Binary128>&, Method, ConstMatrixView<Binary128>,
    ConstMatrixView<Binary128>, bool);
template ScfResult<Binary128> solve(const ScfProblem<Binary128>&, const ScfOptions<Binary128>&,
                                    const std::function<ScfGuess<Binary128>()>&);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template Orthogonalization<MultiPrecision> reduce_overlap<MultiPrecision>(
    ConstMatrixView<MultiPrecision>, const std::type_identity_t<MultiPrecision>&, Index, std::optional<Index>);
template ScfOptions<MultiPrecision> default_options<MultiPrecision>();
template std::optional<MultiPrecision> metric_limit<MultiPrecision>(const ScfResult<MultiPrecision>&);
template ClassRotation<MultiPrecision> canonicalize<MultiPrecision>(
    std::span<const SpeciesBlock>, const Matrix<MultiPrecision>&, Index,
    std::vector<OrbitalLabel>, const std::string&);
template SpinFock<MultiPrecision> spin_fock<MultiPrecision>(const ScfProblem<MultiPrecision>&, Method, ConstMatrixView<MultiPrecision>,
    ConstMatrixView<MultiPrecision>, bool);
template TwoElectronPart<MultiPrecision> two_electron_part<MultiPrecision>(const ScfProblem<MultiPrecision>&, Method, ConstMatrixView<MultiPrecision>,
    ConstMatrixView<MultiPrecision>, bool);
template ScfResult<MultiPrecision> solve(const ScfProblem<MultiPrecision>&,
    const ScfOptions<MultiPrecision>&, const std::function<ScfGuess<MultiPrecision>()>&);
#endif

} // namespace mahoqc::scf

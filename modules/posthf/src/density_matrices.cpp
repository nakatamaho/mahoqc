#include "density_matrices.hpp"
#include "checks.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/rdm/derived.hpp"
#include "transform.hpp"

#include <algorithm>

namespace mahoqc::posthf {
using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::Vector;
using enum linalg::Transpose;

namespace detail {
namespace {
void fits(bool valid) {
    if (!valid)
        throw Error(ErrorKind::internal_error,
                    "Inconsistent arguments of the density matrices of an energy");
}

// Whether the doubles are those of the reference: a block for each pair of spins, its extents, and
// a value for each place. Nothing is read by an extent of the caller.
template <RealScalar R>
bool doubles_fit(const SpinReference<R>& ref, KeptAmplitudes kept,
                 const std::vector<AmplitudeBlock<R>>& blocks) {
    if (kept != KeptAmplitudes::active && kept != KeptAmplitudes::occupied)
        return false;
    const std::vector<SpinCounts> count = spin_counts(ref);
    if (blocks.size() != (count.size() == 1 ? 1U : 3U))
        return false;
    const auto holes = [&](const SpinCounts& s) {
        return kept == KeptAmplitudes::occupied ? s.occupied : s.active;
    };
    for (std::size_t b = 0; b < blocks.size(); ++b) {
        const SpinCounts &s = count[b == 1 ? 1 : 0], &t = count[b == 0 ? 0 : 1];
        const std::array<Index, 4> wanted{holes(s), s.virtuals, holes(t), t.virtuals};
        if (blocks[b].extents != wanted ||
            blocks[b].values.size() !=
                product(product(wanted[0], wanted[1]), product(wanted[2], wanted[3])))
            return false;
    }
    return true;
}
} // namespace

Mp2OrderTwoPlan plan_order_two(Index k, Index n, std::span<const SpinCounts> spins,
                               KeptAmplitudes amplitudes, Index slot) {
    const Index kept = kept_elements(spins, amplitudes), packed = rdm::density_length(n, 2);
    const Index square = product(k, k);
    const Index check = add(product(k, square), product(n, square)); // the first two quarters
    return {product(kept, slot), product(packed, slot),
            product(add(packed, std::max(kept, check)), slot)};
}

template <RealScalar R>
void turn_index(AmplitudeBlock<R>& block, std::size_t axis, ConstMatrixView<R> turn) {
    const auto& e = block.extents;
    fits(axis < 4 && turn.rows() == e[axis] && turn.columns() == e[axis]);
    Index stride = 1;
    for (std::size_t x = 0; x < axis; ++x)
        stride *= e[x];
    const Index size = e[axis], all = block.values.size();
    if (all == 0)
        return;
    Vector<R> image(size);
    for (Index outer = 0; outer < all; outer += stride * size)
        for (Index inner = 0; inner < stride; ++inner) {
            R* const fiber = block.values.data() + outer + inner;
            for (Index p = 0; p < size; ++p) {
                R sum(0);
                for (Index i = 0; i < size; ++i)
                    sum += turn(p, i) * fiber[i * stride];
                image(p) = sum;
            }
            for (Index p = 0; p < size; ++p)
                fiber[p * stride] = image(p);
        }
}

template <RealScalar R>
TwoParticleElements<R>::TwoParticleElements(const SpinReference<R>& ref, const FrameDensities<R>& d,
                                            const Mp2FrameAmplitudes<R>& t)
    : d_(d), t_(t) {
    // Active holes of semicanonical orbitals are no orbitals of the output.
    fits(doubles_fit(ref, t.kept, t.blocks) && d.spins.size() == ref.spins.size() &&
         (ref.method != scf::Method::rohf || t.kept == KeptAmplitudes::occupied));
    for (std::size_t s = 0; s < 2; ++s) {
        const SpinOrbitals<R>& set = ref.spins[std::min(s, ref.spins.size() - 1)];
        const bool all = t.kept == KeptAmplitudes::occupied;
        occupied_[s] = set.occupied;
        place_[s].assign(static_cast<std::size_t>(set.occupied), -1);
        const Index holes = all ? set.occupied : std::ssize(set.active);
        for (Index x = 0; x < holes; ++x)
            place_[s][static_cast<std::size_t>(all ? x : set.active[static_cast<std::size_t>(x)])] =
                x;
    }
}

template <RealScalar R>
R TwoParticleElements<R>::amplitude(std::size_t sigma, std::size_t tau, Index p, Index q, Index r,
                                    Index s) const {
    const Index first = occupied_[sigma], second = occupied_[tau];
    if (p >= first || q >= second || r < first || s < second)
        return R(0);
    const Index i = place_[sigma][static_cast<std::size_t>(p)],
                j = place_[tau][static_cast<std::size_t>(q)], a = r - first, b = s - second;
    if (i < 0 || j < 0)
        return R(0);
    if (t_.blocks.size() == 1) { // the bare t; equal spins by one difference
        const AmplitudeBlock<R>& t = t_.blocks.front();
        return sigma == tau ? R(t(i, a, j, b) - t(i, b, j, a)) : t(i, a, j, b);
    }
    if (sigma == tau)
        return t_.blocks[sigma](i, a, j, b);
    return sigma == 0 ? t_.blocks[2](i, a, j, b) : t_.blocks[2](j, b, i, a);
}

template <RealScalar R>
R TwoParticleElements<R>::operator()(std::size_t sigma, std::size_t tau, Index p, Index q, Index r,
                                     Index s) const {
    const auto d = [&](std::size_t spin, Index x, Index y) -> const R& {
        return d_.spins[d_.spins.size() == 1 ? 0 : spin](x, y);
    };
    R sum = separable<R>(occupied_, sigma, tau, p, q, r, s, d);
    sum += amplitude(sigma, tau, p, q, r, s);
    sum += amplitude(sigma, tau, r, s, p, q);
    return sum;
}

namespace {
// Visits the stored places of a block of order two in their order.
template <class Visit> void stored_places(Index n, Index k_alpha, Visit&& visit) {
    const bool equal = k_alpha != 1;
    Index next = 0;
    for (Index s = 0; s < n; ++s)
        for (Index r = 0; r < (equal ? s : n); ++r)
            for (Index q = 0; q <= s; ++q)
                for (Index p = 0; p < (equal ? q : n); ++p) {
                    if (q == s && p > r)
                        break;
                    visit(next++, p, q, r, s);
                }
}
// The spins of a block.
std::array<std::size_t, 2> spins_of(Index k_alpha) {
    return {k_alpha == 0 ? 1U : 0U, k_alpha == 2 ? 0U : 1U};
}
} // namespace
} // namespace detail

KeptAmplitudes order_two_amplitudes(scf::Method method) {
    return method == scf::Method::rohf ? KeptAmplitudes::occupied : KeptAmplitudes::active;
}

template <RealScalar R> Index packed_order_two_bytes(Index orbitals) {
    return detail::product(rdm::density_length(orbitals, 2), stored_bytes<R>());
}

template <RealScalar R> Mp2OrderTwoPlan plan_mp2_order_two(const SpinReference<R>& ref) {
    const std::vector<detail::SpinCounts> count = detail::spin_counts(ref);
    const Matrix<R>& c = ref.spins.front().coefficients;
    return detail::plan_order_two(c.rows(), c.columns(), count, order_two_amplitudes(ref.method),
                                  stored_bytes<R>());
}

template <RealScalar R> void EnergyDensityMatrices<R>::require_matrices(Matrices d) const {
    detail::fits(d.size() == reference_.spins.size());
    for (const Matrix<R>& m : d)
        detail::fits(m.rows() == orbitals_ && m.columns() == orbitals_);
}
template <RealScalar R>
void EnergyDensityMatrices<R>::require_frame(const FrameDensities<R>& d) const {
    require_matrices(d.spins);
}
template <RealScalar R>
void EnergyDensityMatrices<R>::require_density(const rdm::DensityMatrix<R>& density) const {
    detail::fits(density.order() == 2 && density.orbitals() == orbitals_ &&
                 density.electrons() == electrons_);
}
template <RealScalar R>
void Mp2DensityMatrices<R>::require_densities(const Mp2Densities<R>& densities) const {
    require_matrices(densities.correction);
    detail::fits(densities.spin_summed == reference_.spin_summed &&
                 densities.theta.size() == reference_.spins.size());
    for (const Matrix<R>& m : densities.theta)
        detail::fits(m.rows() == functions_ && m.columns() == orbitals_);
}
template <RealScalar R> ConstMatrixView<R> EnergyDensityMatrices<R>::frame(std::size_t spin) const {
    return reference_.method == scf::Method::rohf ? reference_.common.coefficients
                                                  : reference_.spins[set(spin)].coefficients;
}

template <RealScalar R>
FrameDensities<R> EnergyDensityMatrices<R>::rotate_density(Matrices d) const {
    require_matrices(d);
    const Index n = orbitals_;
    FrameDensities<R> out;
    for (std::size_t s = 0; s < d.size(); ++s) {
        Matrix<R> m = d[s].clone();
        if (reference_.spin_summed)
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p)
                    m(p, q) /= R(2);
        if (reference_.method == scf::Method::rohf) {
            const Matrix<R>& u = reference_.spins[s].rotation;
            Matrix<R> half(n, n);
            linalg::multiply(none, none, R(1), u, d[s], R(0), half);
            linalg::multiply(none, transpose, R(1), half, u, R(0), m);
            for (Index q = 0; q < n; ++q) // the triangle p >= q for both
                for (Index p = 0; p < q; ++p)
                    m(p, q) = m(q, p);
        }
        out.spins.push_back(std::move(m));
    }
    return out;
}

template <RealScalar R>
Mp2FrameAmplitudes<R> Mp2DensityMatrices<R>::rotate_amplitudes(Mp2Densities<R>& densities) const {
    const bool turned = reference_.method == scf::Method::rohf;
    // All of it before anything is taken: after a refusal `densities` is what it was.
    detail::fits(densities.spin_summed == reference_.spin_summed &&
                 detail::doubles_fit(reference_, densities.kept, densities.amplitudes) &&
                 (!turned || densities.kept == KeptAmplitudes::occupied));
    Mp2FrameAmplitudes<R> out{densities.kept, std::move(densities.amplitudes)};
    densities.amplitudes.clear();
    densities.kept = KeptAmplitudes::none;
    for (std::size_t b = 0; turned && b < 3; ++b) {
        const std::array<std::size_t, 2> spins{b == 1 ? 1U : 0U, b == 0 ? 0U : 1U};
        for (const std::size_t space : {0U, 1U}) // i, j, then a, b
            for (const std::size_t side : {0U, 1U}) {
                const SpinOrbitals<R>& s = reference_.spins[spins[side]];
                const Index first = space == 0 ? 0 : s.occupied,
                            size = space == 0 ? s.occupied : orbitals_ - s.occupied;
                detail::turn_index<R>(out.blocks[b], space + 2 * side,
                                      s.rotation.block(first, first, size, size));
            }
    }
    return out;
}

template <RealScalar R>
rdm::DensityMatrix<R> EnergyDensityMatrices<R>::density_one(Matrices d) const {
    const FrameDensities<R> turned = rotate_density(d);
    rdm::DensityMatrix<R> out(1, orbitals_, electrons_);
    for (const Index k_alpha : {0, 1}) {
        const std::size_t spin = k_alpha == 0 ? 1 : 0;
        const Matrix<R>& m = turned.spins[set(spin)];
        const Index occupied = spin == 0 ? electrons_.alpha : electrons_.beta;
        const auto block = out.block(k_alpha);
        for (Index q = 0; q < orbitals_; ++q)
            for (Index p = 0; p <= q; ++p)
                block(p + q * (q + 1) / 2) = p == q && p < occupied ? R(R(1) + m(p, q)) : m(p, q);
    }
    return out;
}

template <RealScalar R>
rdm::DensityMatrix<R> Mp2DensityMatrices<R>::density_two(const FrameDensities<R>& d,
                                                         const Mp2FrameAmplitudes<R>& t) const {
    require_frame(d);
    const detail::TwoParticleElements<R> element(reference_, d, t);
    rdm::DensityMatrix<R> out(2, orbitals_, electrons_);
    for (const Index k_alpha : {2, 1, 0}) {
        const auto block = out.block(k_alpha);
        if (k_alpha == 0 && reference_.spin_summed) { // beta beta is alpha alpha
            const auto same = out.block(2);
            for (Index i = 0; i < block.size(); ++i)
                block(i) = same(i);
            continue;
        }
        const auto [sigma, tau] = detail::spins_of(k_alpha);
        detail::stored_places(orbitals_, k_alpha,
                              [&](Index at, Index p, Index q, Index r, Index s) {
                                  block(at) = element(sigma, tau, p, q, r, s);
                              });
    }
    return out;
}

template <RealScalar R>
void EnergyDensityMatrices<R>::add_separable(rdm::DensityMatrix<R>& density,
                                             const FrameDensities<R>& d) const {
    require_density(density);
    require_frame(d);
    const std::array<Index, 2> occupied{electrons_.alpha, electrons_.beta};
    const auto element = [&](std::size_t spin, Index p, Index q) -> const R& {
        return d.spins[set(spin)](p, q);
    };
    for (const Index k_alpha : {0, 1, 2}) {
        const auto block = density.block(k_alpha);
        const auto [sigma, tau] = detail::spins_of(k_alpha);
        detail::stored_places(
            orbitals_, k_alpha, [&](Index at, Index p, Index q, Index r, Index s) {
                block(at) += detail::separable<R>(occupied, sigma, tau, p, q, r, s, element);
            });
    }
}

template <RealScalar R>
void EnergyDensityMatrices<R>::relax(rdm::DensityMatrix<R>& density, const FrameDensities<R>& from,
                                     const FrameDensities<R>& to) const {
    require_density(density);
    require_frame(from);
    require_frame(to);
    const std::array<Index, 2> occupied{electrons_.alpha, electrons_.beta};
    const auto change = [&](std::size_t spin, Index p, Index q) -> R {
        return to.spins[set(spin)](p, q) - from.spins[set(spin)](p, q);
    };
    for (const Index k_alpha : {0, 1, 2}) {
        const auto block = density.block(k_alpha);
        const auto [sigma, tau] = detail::spins_of(k_alpha);
        detail::stored_places(
            orbitals_, k_alpha, [&](Index at, Index p, Index q, Index r, Index s) {
                R increment(0);
                detail::add_direct(increment, occupied, sigma, tau, p, q, r, s, change);
                if (sigma == tau)
                    detail::subtract_exchange(increment, occupied, sigma, p, q, r, s, change);
                block(at) += increment;
            });
    }
}

// ---- scales of the checks -------------------------------------------------------------------

template <RealScalar R>
EnergyDensityMatrices<R>::EnergyDensityMatrices(const SpinReference<R>& reference,
                                                const scf::ScfProblem<R>& problem,
                                                const scf::Orthogonalization<R>& reduction)
    : reference_(reference), problem_(problem), reduction_(reduction) {
    static_cast<void>(detail::spin_counts(reference)); // the parts of the reference fit together
    const Index k = functions_ = reference.spins.front().coefficients.rows();
    const Index n = orbitals_ = reference.spins.front().coefficients.columns();
    const auto square = [](const auto& m, Index size) {
        return m.rows() == size && m.columns() == size;
    };
    detail::fits(
        n > 0 && problem.eri_shape == std::array<Index, 4>{k, k, k, k} &&
        std::ssize(problem.eri) == detail::product(detail::product(k, k), detail::product(k, k)) &&
        square(problem.overlap, k) && square(problem.kinetic, k) && square(problem.attraction, k) &&
        reduction.spectrum.size() == k && reduction.x.rows() == k && reduction.x.columns() == n);
    if (reference.method == scf::Method::rohf) {
        detail::fits(reference.common.coefficients.rows() == k &&
                     reference.common.coefficients.columns() == n);
        for (const SpinOrbitals<R>& s : reference.spins)
            detail::fits(square(s.rotation, n));
    }
    electrons_ = {reference.spins.front().occupied, reference.spins.back().occupied};
    // The response would refuse it with this text, but its checks come later.
    for (Index i = 0; i < k; ++i)
        detail::finite(reduction.spectrum(i), "overlap eigenvalue");

    const R e = scalar_traits<R>::epsilon();
    R level(1);
    std::optional<R> gap;
    const auto narrow = [&](const R& low, const R& high) {
        const R g = high - low;
        if (!gap || !(*gap <= g)) // one that is not a number stays
            gap = gap && !math::is_finite(*gap) ? *gap : g;
    };
    for (const SpinOrbitals<R>& s : reference.spins) {
        for (Index p = 0; p < n; ++p)
            detail::raise(level, s.energies(p));
        for (Index i = 0; i < s.occupied; ++i)
            for (Index a = s.occupied; a < n; ++a)
                narrow(s.energies(i), s.energies(a));
        for (const Index m : s.frozen)
            for (const Index i : s.active)
                narrow(s.energies(m), s.energies(i));
    }
    largest_ = level;
    for (const R& x : problem.eri)
        detail::raise(largest_, x);
    unit_ = R(64) * math::from_integer<R>(k) * e;
    const R condition = reduction.spectrum(k - 1) / reduction.spectrum(k - n);
    relative_error_ = math::max(unit_, R(condition * e));
    integral_error_ = relative_error_ * largest_;
    // Formed only where a limit does not exist, since it sets the flag of an overflow.
    const auto infinite = []() -> R { return scalar_traits<R>::largest() * R(2); };
    if (gap)
        level_ratio_ = math::is_finite(*gap) ? R(level / *gap) : infinite();
    const std::optional<R> metric = linalg::metric_limit<R>(reduction.spectrum, n);
    // Without a limit of the frame no check with tau_X passes.
    metric_ = metric ? *metric : infinite();
}

template <RealScalar R>
R Mp2DensityMatrices<R>::amplitude_scale(const Mp2AmplitudeSums<R>& sums) const {
    // A_x = (|x| + theta_0) M / |Delta|, and |x| / |Delta| is |t|.
    if (!level_ratio_)
        return R(0);
    return unit_ * *level_ratio_ * largest_ * (sums.magnitudes + integral_error_ * sums.inverses);
}

// ---- checks ---------------------------------------------------------------------------------

template <RealScalar R> bool DensityCheck<R>::passed() const {
    return usable && math::is_finite(value) && math::is_finite(limit) && limit >= R(0) &&
           value <= limit;
}

template <RealScalar R>
void require_checks(std::span<const DensityCheck<R>> checks, std::string_view method) {
    for (const DensityCheck<R>& c : checks) {
        if (c.passed())
            continue;
        std::string text = std::string(method) + " density check " + std::string(c.check) + ", " +
                           std::string(c.matrix);
        for (const auto& [name, what] :
             {std::pair{"spin ", c.spin}, {"removed spin ", c.removed_spin}, {"", c.part}})
            if (!what.empty())
                text += std::string(", ") + name + std::string(what);
        const bool numbers = c.usable && math::is_finite(c.value) && math::is_finite(c.limit);
        throw Error(ErrorKind::numerical_failure,
                    text + (numbers ? ": value=" + format_decimal(c.value) + " must be at most " +
                                          format_decimal(c.limit)
                                    : ": an operand, the value or the limit is not finite"));
    }
}

namespace {
constexpr std::string_view name_of(DensityKind kind) {
    return kind == DensityKind::unrelaxed ? "unrelaxed" : "relaxed";
}
// Every record is made here, so that its value is a magnitude.
template <RealScalar R>
DensityCheck<R> record(std::string_view check, std::string_view matrix, const R& defect,
                       const R& limit, bool usable) {
    DensityCheck<R> out;
    out.check = check;
    out.matrix = matrix;
    out.value = math::abs(defect);
    out.limit = limit;
    out.usable = usable;
    return out;
}
template <RealScalar R> Matrix<R> magnitudes(const Matrix<R>& a) {
    Matrix<R> out(a.rows(), a.columns());
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            out(p, q) = math::abs(a(p, q));
    return out;
}
// (C D) C^T
template <RealScalar R> Matrix<R> over_functions(const Matrix<R>& c, const Matrix<R>& d) {
    Matrix<R> half(c.rows(), c.columns()), out(c.rows(), c.rows());
    linalg::multiply(none, none, R(1), c, d, R(0), half);
    linalg::multiply(none, transpose, R(1), half, c, R(0), out);
    return out;
}
// Scaled, so that no square leaves the range.
template <RealScalar R> R frobenius(const Matrix<R>& a) {
    RootOfSquares<R> sum;
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            sum.add(R(1), a(p, q));
    return sum.root();
}
} // namespace

template <RealScalar R>
std::array<R, 2> EnergyDensityMatrices<R>::overlap_trace(std::size_t set,
                                                         const Matrix<R>& d) const {
    const Matrix<R>& c = reference_.spins[set].coefficients;
    const Matrix<R> over = over_functions<R>(c, d),
                    size = over_functions<R>(magnitudes<R>(c), magnitudes<R>(d));
    R trace(0), sizes(0);
    for (Index nu = 0; nu < functions_; ++nu) {
        R column(0), column_size(0); // no sum has more than K terms at a time
        for (Index mu = 0; mu < functions_; ++mu) {
            column += over(mu, nu) * problem_.overlap(mu, nu);
            column_size += size(mu, nu) * math::abs(problem_.overlap(mu, nu));
        }
        trace += column;
        sizes += column_size;
    }
    return {trace, R(unit_ * sizes + metric_ * frobenius<R>(d))};
}

template <RealScalar R>
std::array<R, 2> EnergyDensityMatrices<R>::fock_sum(const R& scale, Matrices d) const {
    // Over a column, the columns, the spins: no sum has more than K terms at a time.
    R sum(0), sizes(0), levels(0);
    for (std::size_t at = 0; at < d.size(); ++at) {
        const SpinOrbitals<R>& s = reference_.spins[at];
        R spin(0), spin_size(0);
        for (Index q = 0; q < orbitals_; ++q) {
            R column(0), column_size(0);
            for (Index p = 0; p < orbitals_; ++p) {
                const R &x = d[at](p, q), &f = s.fock(p, q);
                const R size = math::abs(x);
                column += x * f;
                column_size += size * math::abs(f);
                if ((p < s.occupied) == (q < s.occupied))
                    levels += size * math::abs(R(p == q ? R(f - s.energies(p)) : f));
            }
            spin += column;
            spin_size += column_size;
        }
        sum += spin;
        sizes += spin_size;
    }
    return {sum, R(scale + unit_ * sizes + levels)};
}

template <RealScalar R>
typename EnergyDensityMatrices<R>::FockSum EnergyDensityMatrices<R>::fock_sum(Matrices d) const {
    require_matrices(d);
    const auto [value, limit] = fock_sum(R(0), d);
    return {value, limit};
}

template <RealScalar R>
typename EnergyDensityMatrices<R>::Checks EnergyDensityMatrices<R>::check_trace(DensityKind kind,
                                                                                Matrices d) const {
    require_matrices(d);
    Checks out;
    check_traces(out, kind, d);
    return out;
}

template <RealScalar R>
CheckLimits<R> Mp2DensityMatrices<R>::limits(const Mp2Densities<R>& densities, Matrices d) const {
    require_densities(densities);
    require_matrices(d);
    CheckLimits<R> out;
    for (std::size_t spin = 0; spin < 2; ++spin) {
        out.trace[spin] = overlap_trace(set(spin), d[set(spin)])[1];
        if (reference_.spin_summed)
            out.trace[spin] /= R(2);
    }
    out.energy = fock_sum(amplitude_scale(densities.sums), d)[1];
    return out;
}

template <RealScalar R>
CheckLimits<R> limits_of_order_one(std::span<const DensityCheck<R>> checks, DensityKind kind) {
    const auto only = [&](std::string_view check, std::string_view spin) -> const R* {
        const R* found = nullptr;
        for (const DensityCheck<R>& c : checks) {
            if (c.check != check || c.matrix != name_of(kind) || c.spin != spin)
                continue;
            detail::fits(found == nullptr);
            found = &c.limit;
        }
        return found;
    };
    const R *summed = only("trace", "summed"), *alpha = only("trace", "alpha"),
            *beta = only("trace", "beta"), *energy = only("energy_one", "");
    // One record for both spins of RHF, whose matrices of one spin are half of the sum, or two.
    detail::fits(energy != nullptr && (summed == nullptr) != (alpha == nullptr) &&
                 (alpha == nullptr) == (beta == nullptr));
    CheckLimits<R> out;
    out.trace = summed ? std::array<R, 2>{R(*summed / R(2)), R(*summed / R(2))}
                       : std::array<R, 2>{*alpha, *beta};
    out.energy = *energy;
    return out;
}

template <RealScalar R>
void EnergyDensityMatrices<R>::check_traces(Checks& to, DensityKind kind, Matrices d) const {
    for (std::size_t at = 0; at < d.size(); ++at) {
        const auto [trace, limit] = overlap_trace(at, d[at]);
        to.push_back(record("trace", name_of(kind), trace, limit,
                            detail::all_finite<R>(d[at]) &&
                                detail::all_finite<R>(reference_.spins[at].coefficients) &&
                                detail::all_finite<R>(problem_.overlap)));
        to.back().spin = reference_.spin_summed ? "summed" : detail::spin_names[at];
    }
}

template <RealScalar R>
typename Mp2DensityMatrices<R>::Checks
Mp2DensityMatrices<R>::check_one(const Mp2Densities<R>& densities,
                                 const Mp2CheckEnergies<R>& energies) const {
    require_densities(densities);
    const Mp2AmplitudeSums<R>& sums = densities.sums;
    const std::string_view kind = name_of(DensityKind::unrelaxed);
    Checks out;
    for (std::size_t at = 0; at < reference_.spins.size(); ++at) {
        const SpinOrbitals<R>& s = reference_.spins[at];
        const Matrix<R>& d = densities.correction[at];
        if (s.labels.empty())
            continue;
        R within(0), between(0);
        for (Index q = 0; q < orbitals_; ++q)
            for (Index p = 0; p < orbitals_; ++p)
                if (s.labels[static_cast<std::size_t>(p)].species !=
                    s.labels[static_cast<std::size_t>(q)].species)
                    detail::raise((p < s.occupied) == (q < s.occupied) ? within : between, d(p, q));
        const auto add = [&](const char* part, const R& value, const R& limit) {
            out.push_back(record("species", kind, value, limit, detail::all_finite<R>(d)));
            out.back().spin = reference_.spin_summed ? "summed" : detail::spin_names[at];
            out.back().part = part;
        };
        add("within", within,
            R(R(8) * integral_error_ * sums.amplitudes.root() * sums.factors.root()));
        // The singles of this spin exist, and with them a gap.
        if (reference_.method == scf::Method::rohf && !s.active.empty() && s.occupied < orbitals_)
            add("between", between, R(relative_error_ * *level_ratio_));
    }
    check_traces(out, DensityKind::unrelaxed, densities.correction);
    // The diagonal of C^T Theta from the matrix that is handed over. `measured` has the same traces
    // from the time when it was formed, which would not show a later change.
    std::array<std::array<R, 2>, 2> theta{}; // occupied and virtual, by spin
    for (std::size_t at = 0; at < reference_.spins.size(); ++at) {
        const SpinOrbitals<R>& s = reference_.spins[at];
        for (Index p = 0; p < orbitals_; ++p) {
            R element(0);
            for (Index mu = 0; mu < functions_; ++mu)
                element += s.coefficients(mu, p) * densities.theta[at](mu, p);
            theta[p < s.occupied ? 0 : 1][at] += element;
        }
    }
    const bool doubles = math::is_finite(energies.doubles);
    for (const std::size_t part : {0U, 1U}) {
        out.push_back(record("theta_trace", "theta",
                             R(theta[part][0] + theta[part][1] - R(4) * energies.doubles),
                             R(R(4) * amplitude_scale(sums)), doubles));
        out.back().part = part == 0 ? "occupied" : "virtual";
    }
    const auto [sum, limit] = fock_sum(amplitude_scale(densities.sums), densities.correction);
    out.push_back(
        record("energy_one", kind, R(sum - (energies.singles - energies.doubles)), limit, true));
    return out;
}

template <RealScalar R>
typename Mp2DensityMatrices<R>::Checks
Mp2DensityMatrices<R>::check_one(const Mp2Densities<R>& densities, Matrices relaxed,
                                 const Mp2CheckEnergies<R>& energies) const {
    require_densities(densities);
    require_matrices(relaxed);
    Checks out;
    check_traces(out, DensityKind::relaxed, relaxed);
    const auto [sum, limit] = fock_sum(amplitude_scale(densities.sums), relaxed);
    out.push_back(record("energy_one", name_of(DensityKind::relaxed),
                         R(sum - (energies.singles - energies.doubles) - energies.correction),
                         limit, true));
    return out;
}

// ---- occupations ----------------------------------------------------------------------------

namespace {
// Decreasing; empty if the eigensolver fails.
template <RealScalar R> Vector<R> decreasing_eigenvalues(Matrix<R> m) {
    const Index n = m.rows();
    Vector<R> ascending(n), out(n);
    try {
        linalg::symmetric_eigen(m.view(), ascending.view());
    } catch (const Error& e) {
        if (e.kind() != ErrorKind::numerical_failure)
            throw;
        return {};
    }
    for (Index i = 0; i < n; ++i)
        out(i) = ascending(n - 1 - i);
    return out;
}
} // namespace

template <RealScalar R> Occupations<R> EnergyDensityMatrices<R>::occupations(Matrices d) const {
    require_matrices(d);
    const Index n = orbitals_;
    Occupations<R> out;
    Matrix<R> sum(n, n);
    for (std::size_t at = 0; at < d.size(); ++at) {
        const SpinOrbitals<R>& s = reference_.spins[at];
        Matrix<R> gamma = d[at].clone();
        for (Index i = 0; i < s.occupied; ++i)
            gamma(i, i) += R(reference_.spin_summed ? 2 : 1);
        // Q = X^T (S C)
        const Matrix<R> sc = linalg::multiply_accurate<R>(problem_.overlap, s.coefficients);
        Matrix<R> q(n, n), half(n, n);
        linalg::multiply(transpose, none, R(1), reduction_.x, sc, R(0), q);
        linalg::multiply(none, none, R(1), q, gamma, R(0), half);
        linalg::multiply(none, transpose, R(1), half, q, R(1), sum);
        if (!reference_.spin_summed)
            out.spins.push_back(decreasing_eigenvalues(std::move(gamma)));
    }
    out.spin_summed = decreasing_eigenvalues(std::move(sum));
    return out;
}

template <RealScalar R>
typename EnergyDensityMatrices<R>::Checks
EnergyDensityMatrices<R>::check_occupations(DensityKind kind, Matrices d,
                                            const Occupations<R>& found) const {
    require_matrices(d);
    detail::fits(found.spins.size() == (reference_.spin_summed ? 0U : 2U));
    Checks out;
    std::array<R, 2> trace{};
    bool finite = true;
    for (std::size_t at = 0; at < d.size(); ++at) {
        trace[at] = overlap_trace(at, d[at])[1];
        finite = finite && detail::all_finite<R>(d[at]);
    }
    const auto add = [&](const Vector<R>& values, Index electrons, const R& traces,
                         std::string_view spin) {
        // The norm of gamma is that of its eigenvalues.
        const bool solved = values.size() == orbitals_;
        R sum(0), sizes(0);
        RootOfSquares<R> norm;
        for (Index i = 0; i < values.size(); ++i) {
            sum += values(i);
            sizes += math::abs(values(i));
            norm.add(R(1), values(i));
        }
        out.push_back(record("occupations", name_of(kind),
                             R(sum - math::from_integer<R>(electrons)),
                             R(unit_ * sizes + metric_ * norm.root() + traces), solved && finite));
        out.back().spin = spin;
    };
    add(found.spin_summed, electrons_.alpha + electrons_.beta, R(trace[0] + trace[1]), "summed");
    for (std::size_t at = 0; at < found.spins.size(); ++at)
        add(found.spins[at], at == 0 ? electrons_.alpha : electrons_.beta, trace[at],
            detail::spin_names[at]);
    return out;
}

// ---- order two ------------------------------------------------------------------------------

// Sums over the elements of one block, all places p, q, r, s.
template <RealScalar R> struct EnergyDensityMatrices<R>::EnergyTerms {
    R energy{};    // of (pr|qs) Gamma
    R integrals{}; // of |(pr|qs) - (ps|qr)| |Gamma|, without the second integral for alpha beta
    R elements{};  // of |Gamma|
    void add(const EnergyTerms& x) {
        energy += x.energy;
        integrals += x.integrals;
        elements += x.elements;
    }
};

// `blocks` of the matrix with p, r over the orbitals of the first spin and q, s over those of the
// second. The four quarters for one s at a time; of the arrays two exist at once. The sums run over
// p, then r, then q, then s, so that none has more than K terms.
template <RealScalar R>
void EnergyDensityMatrices<R>::contract(std::array<EnergyTerms, 3>& to,
                                        const rdm::DensityMatrix<R>& density,
                                        const std::array<std::size_t, 2>& spins,
                                        std::span<const Index> blocks) const {
    const Index k = functions_, n = orbitals_, square = k * k;
    const ConstMatrixView<R> integrals(problem_.eri.data(), square * k, k, square * k),
        first = frame(spins[0]), second = frame(spins[1]);
    const detail::PackedReader<R> gamma(density);
    for (Index s = 0; s < n; ++s) {
        Matrix<R> two(square, n); // (mu nu|q s) as (mu, nu, q)
        {
            Matrix<R> one(square, k); // (mu nu|lambda s)
            linalg::multiply(none, none, R(1), integrals, second.block(0, s, k, 1), R(0),
                             linalg::MatrixView<R>(one.data(), square * k, 1, square * k));
            linalg::multiply(none, none, R(1), one, second, R(0), two);
        }
        Matrix<R> three(n, k * n); // (p nu|q s) as (p, nu, q)
        linalg::multiply(transpose, none, R(1), first, ConstMatrixView<R>(two.data(), k, k * n, k),
                         R(0), three);
        two = {};
        Matrix<R> four(n, n * n); // (p r|q s) as (p, r, q)
        for (Index q = 0; q < n; ++q)
            linalg::multiply(none, none, R(1), three.block(0, k * q, n, k), first, R(0),
                             four.block(0, n * q, n, n));
        three = {};
        for (const Index block : blocks) {
            const bool equal = block != 1;
            EnergyTerms over_q;
            for (Index q = 0; q < n; ++q) {
                EnergyTerms over_r;
                for (Index r = 0; r < n; ++r) {
                    EnergyTerms over_p;
                    for (Index p = 0; p < n; ++p) {
                        const R x = gamma(block, p, q, r, s), size = math::abs(x);
                        const R& direct = four(p, r + n * q);
                        over_p.energy += direct * x;
                        // (ps|qr) = (qr|ps)
                        over_p.integrals +=
                            math::abs(equal ? R(direct - four(q, r + n * p)) : direct) * size;
                        over_p.elements += size;
                    }
                    over_r.add(over_p);
                }
                over_q.add(over_r);
            }
            to[static_cast<std::size_t>(block)].add(over_q);
        }
    }
}

template <RealScalar R>
OrderTwoValues<R> EnergyDensityMatrices<R>::check_order_two(
    DensityKind kind, const rdm::DensityMatrix<R>& density, const FrameDensities<R>& d,
    const CheckLimits<R>& limits, const R& target,
    const std::type_identity_t<FrameDensities<R>>* rest) const {
    require_density(density);
    require_frame(d);
    if (rest != nullptr)
        require_frame(*rest);
    const Index n = orbitals_, k = functions_;
    const std::array<Index, 2> count{electrons_.alpha, electrons_.beta};
    OrderTwoValues<R> out;
    const auto finite = [&](std::size_t spin) { return detail::all_finite<R>(d.spins[set(spin)]); };
    // MPG-EQ-015 or CCG-EQ-070, left side by the module of the container, right side here.
    const std::array<rdm::PartialTrace<R>, 2> traced{
        rdm::partial_trace(density, rdm::RemovedSpin::alpha),
        rdm::partial_trace(density, rdm::RemovedSpin::beta)};
    for (std::size_t sigma = 0; sigma < d.spins.size(); ++sigma)
        for (std::size_t tau = 0; tau < 2; ++tau) {
            const Matrix<R>& m = d.spins[set(sigma)];
            const Matrix<R>& left = rest != nullptr ? rest->spins[set(sigma)] : m;
            const Index first = sigma == 0 ? n * (n + 1) / 2 : 0; // the beta block comes first
            R worst(0), size(0);
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p <= q; ++p) {
                    const Index own = sigma == tau ? 1 : 0, filled_p = p < count[sigma] ? 1 : 0,
                                filled_q = q < count[sigma] ? 1 : 0;
                    const R gamma = R(p == q ? filled_p : 0) + m(p, q),
                            electrons = math::from_integer<R>(count[tau]);
                    const R right = (electrons - R(own)) * gamma +
                                    R(own * (1 - filled_p - filled_q)) * left(p, q);
                    detail::raise(worst,
                                  R(traced[tau].values(first + p + q * (q + 1) / 2) - right));
                    R sizes = electrons * math::abs(gamma) + math::abs(m(p, q));
                    if (rest != nullptr)
                        sizes += math::abs(left(p, q));
                    for (Index r = 0; r < n; ++r) {
                        const Index at = sigma == 0 ? 0 : n, removed = (tau == 0 ? 0 : n) + r;
                        const std::array<Index, 2> up{at + p, removed}, down{at + q, removed};
                        sizes += math::abs(density.element(up, down));
                    }
                    detail::raise(size, sizes);
                }
            out.checks.push_back(record("partial_trace", name_of(kind), worst,
                                        R(unit_ * size + limits.trace[tau]),
                                        finite(sigma) && detail::all_finite<R>(left)));
            out.checks.back().spin = detail::spin_names[sigma];
            out.checks.back().removed_spin = detail::spin_names[tau];
        }

    std::array<EnergyTerms, 3> terms;
    if (reference_.method == scf::Method::uhf) {
        const std::array<Index, 3> blocks{2, 0, 1};
        contract(terms, density, {0, 0}, std::span(blocks).subspan(0, 1));
        contract(terms, density, {1, 1}, std::span(blocks).subspan(1, 1));
        contract(terms, density, {0, 1}, std::span(blocks).subspan(2, 1));
    } else {
        contract(terms, density, {0, 0}, std::array<Index, 3>{2, 0, 1});
    }
    // Over sigma and tau alpha beta stands for beta alpha too, and in <PQ||RS> for four orders.
    const auto& [beta_beta, alpha_beta, alpha_alpha] = terms;
    const R two = (alpha_alpha.energy + beta_beta.energy) / R(2) + alpha_beta.energy;
    const R integrals = (alpha_alpha.integrals + beta_beta.integrals) / R(4) + alpha_beta.integrals;
    const R elements = alpha_alpha.elements + beta_beta.elements + R(2) * alpha_beta.elements;
    Matrix<R> h(k, k);
    for (Index q = 0; q < k; ++q)
        for (Index p = 0; p < k; ++p)
            h(p, q) = problem_.kinetic(p, q) + problem_.attraction(p, q);
    R one(0), one_size(0);
    for (std::size_t spin = 0; spin < 2; ++spin) {
        const ConstMatrixView<R> c = frame(spin);
        Matrix<R> half(n, k), turned(n, n);
        linalg::multiply(transpose, none, R(1), c, h, R(0), half);
        linalg::multiply(none, none, R(1), half, c, R(0), turned);
        R sum(0), sizes(0);
        for (Index q = 0; q < n; ++q) {
            R column(0), column_size(0);
            for (Index p = 0; p < n; ++p) {
                const R x = R(p == q && p < count[spin] ? 1 : 0) + d.spins[set(spin)](p, q);
                column += turned(p, q) * x;
                column_size += math::abs(turned(p, q)) * math::abs(x);
            }
            sum += column;
            sizes += column_size;
        }
        one += sum;
        one_size += sizes;
    }
    const R& repulsion = problem_.nuclear_repulsion;
    out.energy = repulsion + one + two;
    out.target = target;
    out.whole_trace = R(2) * (rdm::block_trace(density, 0) + rdm::block_trace(density, 1) +
                              rdm::block_trace(density, 2));
    out.checks.push_back(
        record("energy_two", name_of(kind), R(out.energy - out.target),
               R(limits.energy + unit_ * (math::abs(repulsion) + one_size + integrals) +
                 integral_error_ * elements / R(2)),
               detail::all_finite<R>(h) && detail::all_finite<R>(frame(0)) &&
                   detail::all_finite<R>(frame(1)) && finite(0) && finite(1)));
    return out;
}

template <RealScalar R>
OrderTwoValues<R>
Mp2DensityMatrices<R>::check_two(DensityKind kind, const rdm::DensityMatrix<R>& density,
                                 const FrameDensities<R>& d, const CheckLimits<R>& limits,
                                 const Mp2CheckEnergies<R>& energies) const {
    return this->check_order_two(
        kind, density, d, limits,
        kind == DensityKind::relaxed ? R(energies.total + energies.correction) : energies.total,
        nullptr);
}

#define MAHOQC_INSTANTIATE_DENSITY_MATRICES(Real)                                                  \
    template void detail::turn_index<Real>(AmplitudeBlock<Real>&, std::size_t,                     \
                                           linalg::ConstMatrixView<Real>);                         \
    template class detail::TwoParticleElements<Real>;                                              \
    template Mp2OrderTwoPlan plan_mp2_order_two<Real>(const SpinReference<Real>&);                 \
    template struct DensityCheck<Real>;                                                            \
    template Index packed_order_two_bytes<Real>(Index);                                            \
    template void require_checks<Real>(std::span<const DensityCheck<Real>>, std::string_view);     \
    template CheckLimits<Real> limits_of_order_one<Real>(std::span<const DensityCheck<Real>>,      \
                                                         DensityKind);                             \
    template class EnergyDensityMatrices<Real>;                                                    \
    template class Mp2DensityMatrices<Real>
MAHOQC_INSTANTIATE_DENSITY_MATRICES(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_DENSITY_MATRICES(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_DENSITY_MATRICES(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_DENSITY_MATRICES(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_DENSITY_MATRICES
} // namespace mahoqc::posthf

#include "densities.hpp"
#include "checks.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "transform.hpp"

#include <algorithm>

namespace mahoqc::posthf {
namespace detail {
namespace {
using linalg::ConstMatrixView;
using linalg::Matrix;
using linalg::MatrixView;
using enum linalg::Transpose;

bool active(const SpinCounts& s) { return s.active > 0 && s.virtuals > 0; }

void fits(bool valid) {
    if (!valid)
        throw Error(ErrorKind::internal_error, "Inconsistent reference of the MP2 densities");
}

// Sums with one correction for each element, as those of the energy.
template <RealScalar R> struct MatrixSum {
    Matrix<R> value, correction;
    MatrixSum(Index rows, Index columns) : value(rows, columns), correction(rows, columns) {}
    void add(const Matrix<R>& term) {
        for (Index q = 0; q < value.columns(); ++q)
            for (Index p = 0; p < value.rows(); ++p) {
                const R y = term(p, q) - correction(p, q), next = value(p, q) + y;
                correction(p, q) = (next - value(p, q)) - y;
                value(p, q) = next;
            }
    }
};

template <RealScalar R>
void require_finite(ConstMatrixView<R> m, const std::string& spin, const char* what) {
    if (!all_finite<R>(m))
        failure("densities: nonfinite " + spin + " " + what);
}

// The active holes and the virtual orbitals of a spin, and the sums of step 5.
template <RealScalar R> struct Spin {
    const SpinOrbitals<R>& set;
    SpinCounts count;
    Matrix<R> holes;
    MatrixSum<R> dij, dab, theta_i, theta_a;
    Matrix<R> singles;

    Spin(const SpinOrbitals<R>& s, const SpinCounts& c)
        : set(s), count(c), holes(s.coefficients.rows(), c.active), dij(c.active, c.active),
          dab(c.virtuals, c.virtuals), theta_i(s.coefficients.rows(), c.active),
          theta_a(s.coefficients.rows(), c.virtuals) {
        for (Index i = 0; i < c.active; ++i)
            for (Index m = 0; m < holes.rows(); ++m)
                holes(m, i) = s.coefficients(m, hole(i));
    }
    Index hole(Index i) const { return set.active[static_cast<std::size_t>(i)]; }
    ConstMatrixView<R> particles() const {
        return set.coefficients.block(0, count.occupied, holes.rows(), count.virtuals);
    }
    const R& level(Index i) const { return set.energies(hole(i)); }
    const R& particle_level(Index a) const { return set.energies(count.occupied + a); }
};

// Step 4 of the schedule for the second hole j: integrals (ia|jb), stored as (i, a, b), become
// amplitudes in place. `exchange` for equal spins; a pair a < b is read before it is written.
template <RealScalar R>
void divide(Matrix<R>& x, const Spin<R>& s, const Spin<R>& t, Index j, bool exchange,
            const std::string& name) {
    const Index v = s.count.virtuals;
    const auto over = [&](const R& numerator, Index i, Index a, Index b) -> R {
        const R delta = -((s.particle_level(a) - s.level(i)) + (t.particle_level(b) - t.level(j)));
        const R value = numerator / delta;
        if (!math::is_finite(delta) || !math::is_finite(value))
            failure("densities: nonfinite " + name + " amplitude (i,a,j,b)=" +
                    std::to_string(s.hole(i)) + "," + std::to_string(s.count.occupied + a) + "," +
                    std::to_string(t.hole(j)) + "," + std::to_string(t.count.occupied + b));
        return value;
    };
    for (Index b = 0; b < t.count.virtuals; ++b)
        for (Index a = 0; a < (exchange ? b + 1 : v); ++a)
            for (Index i = 0; i < s.count.active; ++i) {
                R& direct = x(i, a + v * b);
                if (!exchange) {
                    direct = over(direct, i, a, b);
                    continue;
                }
                // Equal holes or particles are no double: the integrals cancel exactly.
                R& swapped = x(i, b + v * a);
                const R value = over(R(direct - swapped), i, a, b);
                const bool none = a == b || i == j;
                direct = none ? R(0) : value;
                swapped = none ? R(0) : R(-value);
            }
}

// One amplitude, or several of one weight, in the scales of the checks.
template <RealScalar R>
void weigh(Mp2AmplitudeSums<R>& sums, const R& weight, const R& t, const R& delta) {
    const R inverse = R(1) / math::abs(delta);
    sums.magnitudes += weight * math::abs(t);
    sums.inverses += weight * inverse;
    sums.amplitudes.add(weight, t);
    sums.factors.add(weight, inverse);
}
// The doubles of the second hole j. With all orders of equal spins each counts a quarter, and the
// bare t of a closed shell stands for one pair of opposite and two of equal spins.
template <RealScalar R>
void weigh(Mp2AmplitudeSums<R>& sums, const Matrix<R>& x, const Spin<R>& s, const Spin<R>& t,
           Index j, bool equal, bool closed) {
    const Index v = s.count.virtuals;
    for (Index b = 0; b < t.count.virtuals; ++b)
        for (Index a = 0; a < v; ++a)
            for (Index i = 0; i < s.count.active; ++i) {
                const R delta =
                    (s.particle_level(a) - s.level(i)) + (t.particle_level(b) - t.level(j));
                const R& bare = x(i, a + v * b);
                if (closed || !equal)
                    weigh(sums, R(1), bare, delta);
                if (!equal || i == j || a == b)
                    continue;
                if (closed)
                    weigh(sums, R(R(1) / R(2)), R(bare - x(i, b + v * a)), delta);
                else
                    weigh(sums, R(R(1) / R(4)), bare, delta);
            }
}

// What one second hole adds to the sums of a spin, step 5. MPG-EQ-007 and MPG-EQ-008; with
// one set of orbitals MPG-EQ-009. x is (jb|mu a) as (mu, a, b), y is (jb|mu i) as (mu, i, b).
template <RealScalar R> struct Increments {
    Matrix<R> dij, dab, theta_i, theta_a, tilde;
    Increments(Index k, Index o, Index v)
        : dij(o, o), dab(v, v), theta_i(k, o), theta_a(k, v), tilde(o, v) {}

    void spin_block(const Matrix<R>& t, const Matrix<R>& x, const Matrix<R>& y, bool equal) {
        const Index o = dij.rows(), v = dab.rows(), k = theta_i.rows();
        const R weight = equal ? R(R(1) / R(2)) : R(1);
        linalg::multiply(none, transpose, R(-weight), t, t, R(0), dij);
        linalg::multiply(none, transpose, R(2), x, t, R(0), theta_i);
        for (Index b = 0; b < t.columns() / v; ++b) {
            const ConstMatrixView<R> part = t.block(0, v * b, o, v);
            const R before = R(b ? 1 : 0);
            linalg::multiply(transpose, none, weight, part, part, before, dab);
            linalg::multiply(none, none, R(2), y.block(0, o * b, k, o), part, before, theta_a);
        }
    }
    void closed_shell(const Matrix<R>& t, const Matrix<R>& x, const Matrix<R>& y) {
        const Index o = dij.rows(), v = dab.rows(), k = theta_i.rows();
        for (Index b = 0; b < v; ++b) {
            const ConstMatrixView<R> bare = t.block(0, v * b, o, v);
            for (Index a = 0; a < v; ++a)
                for (Index i = 0; i < o; ++i)
                    tilde(i, a) = R(2) * bare(i, a) - t(i, b + v * a);
            const R before = R(b ? 1 : 0);
            linalg::multiply(none, transpose, R(-2), tilde, bare, before, dij);
            linalg::multiply(transpose, none, R(2), tilde, bare, before, dab);
            linalg::multiply(none, transpose, R(4), x.block(0, v * b, k, v), tilde, before,
                             theta_i);
            linalg::multiply(none, none, R(4), y.block(0, o * b, k, o), tilde, before, theta_a);
        }
    }
    void add_to(Spin<R>& s) const {
        s.dij.add(dij);
        s.dab.add(dab);
        s.theta_i.add(theta_i);
        s.theta_a.add(theta_a);
    }
};

template <RealScalar R> struct Kept {
    KeptAmplitudes over;
    std::vector<AmplitudeBlock<R>>& blocks;

    Index holes(const SpinCounts& s) const {
        return over == KeptAmplitudes::occupied ? s.occupied : s.active;
    }
    Index place(const Spin<R>& s, Index i) const {
        return over == KeptAmplitudes::occupied ? s.hole(i) : i;
    }
    void reserve(const SpinCounts& s, const SpinCounts& t) {
        AmplitudeBlock<R> block;
        block.extents = {holes(s), s.virtuals, holes(t), t.virtuals};
        block.values = linalg::Vector<R>(holes(s) * s.virtuals * holes(t) * t.virtuals);
        blocks.push_back(std::move(block));
    }
    void copy(std::size_t at, const Matrix<R>& t, const Spin<R>& s, const Spin<R>& u, Index j) {
        AmplitudeBlock<R>& block = blocks[at];
        const auto [o, v, holes_j, particles] = block.extents;
        for (Index b = 0; b < particles; ++b)
            for (Index a = 0; a < v; ++a)
                for (Index i = 0; i < s.count.active; ++i)
                    block.values(place(s, i) + o * (a + v * (place(u, j) + holes_j * b))) =
                        t(i, a + v * b);
    }
};

// Steps 1 to 5 for all second holes of `t`.
template <RealScalar R>
void second_holes(std::span<const R> eri, std::vector<Spin<R>>& spins, std::size_t tau, bool closed,
                  Kept<R>& kept, Mp2AmplitudeSums<R>& sums) {
    const Spin<R>& t = spins[tau];
    const Index k = t.holes.rows(), square = k * k, v = t.count.virtuals;
    const ConstMatrixView<R> integrals(eri.data(), square * k, k, square * k);
    std::vector<Increments<R>> increments;
    for (const Spin<R>& s : spins)
        increments.emplace_back(k, s.count.active, s.count.virtuals);
    for (Index j = 0; j < t.count.active; ++j) {
        Matrix<R> two(square, v); // (jb|lambda kappa) as (lambda, kappa, b)
        {
            Matrix<R> one(square, k); // (j nu|lambda kappa) as (lambda, kappa, nu)
            linalg::multiply(none, none, R(1), integrals, t.holes.block(0, j, k, 1), R(0),
                             MatrixView<R>(one.data(), square * k, 1, square * k));
            linalg::multiply(none, none, R(1), one, t.particles(), R(0), two);
        }
        for (std::size_t sigma = 0; sigma < spins.size(); ++sigma) {
            Spin<R>& s = spins[sigma];
            if (!active(s.count))
                continue;
            const Index o = s.count.active, w = s.count.virtuals;
            Matrix<R> x(k, w * v), y(k, o * v), amplitude(o, w * v);
            for (Index b = 0; b < v; ++b) {
                const ConstMatrixView<R> slice(&two(0, b), k, k, k);
                linalg::multiply(none, none, R(1), slice, s.particles(), R(0),
                                 x.block(0, w * b, k, w));
                linalg::multiply(none, none, R(1), slice, s.holes, R(0), y.block(0, o * b, k, o));
            }
            linalg::multiply(transpose, none, R(1), s.holes, x, R(0), amplitude);
            const bool equal = sigma == tau;
            const std::string name =
                closed ? "closed-shell" : std::string(spin_names[sigma]) + "-" + spin_names[tau];
            divide(amplitude, s, t, j, equal && !closed, name);
            // Of the two opposite-spin sets the one with j of spin beta is counted and kept.
            if (equal || tau == 1) {
                weigh(sums, amplitude, s, t, j, equal, closed);
                if (kept.over != KeptAmplitudes::none)
                    kept.copy(equal ? tau : 2, amplitude, s, t, j);
            }
            if (closed)
                increments[sigma].closed_shell(amplitude, x, y);
            else
                increments[sigma].spin_block(amplitude, x, y, equal);
            increments[sigma].add_to(s);
        }
    }
}

// Every reported value must be finite: sums of finite elements can leave the range.
template <RealScalar R> void measure(const SpinReference<R>& ref, Mp2Densities<R>& out) {
    const auto reported = [](const R& x, const std::string& what) {
        if (!math::is_finite(x))
            failure("densities: nonfinite " + what);
    };
    Mp2DensityValues<R>& m = out.measured;
    for (std::size_t spin = 0; spin < ref.spins.size(); ++spin) {
        const SpinOrbitals<R>& s = ref.spins[spin];
        const Matrix<R>&d = out.correction[spin], &ao = out.theta[spin];
        const Index n = d.rows();
        Matrix<R> theta(n, n), fd(n, n), df(n, n);
        linalg::multiply(transpose, none, R(1), s.coefficients, ao, R(0), theta);
        linalg::multiply(none, none, R(1), s.fock, d, R(0), fd);
        linalg::multiply(none, none, R(1), d, s.fock, R(0), df);
        for (Index p = 0; p < n; ++p) {
            m.trace[spin] += d(p, p);
            (p < s.occupied ? m.theta_occupied : m.theta_virtual)[spin] += theta(p, p);
            for (Index q = 0; q < n; ++q)
                m.fock_contraction += d(p, q) * s.fock(p, q);
        }
        const std::string name = ref.spin_summed ? "closed-shell" : spin_names[spin];
        reported(m.trace[spin], name + " trace of D(0)");
        reported(m.theta_occupied[spin], name + " trace of Theta");
        reported(m.theta_virtual[spin], name + " trace of Theta");
        const auto relation = [&](Index p, Index q) {
            raise(m.rotation_defect, R((theta(p, q) - theta(q, p)) + R(2) * (fd(p, q) - df(p, q))));
        };
        for (const Index i : s.active)
            for (const Index j : s.active)
                relation(i, j);
        for (Index a = s.occupied; a < n; ++a)
            for (Index b = s.occupied; b < n; ++b)
                relation(a, b);
        if (s.labels.empty())
            continue;
        if (!m.species_correction)
            m.species_correction = m.species_theta = R(0);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                if (s.labels[static_cast<std::size_t>(p)].species !=
                    s.labels[static_cast<std::size_t>(q)].species) {
                    raise(*m.species_correction, d(p, q));
                    raise(*m.species_theta, theta(p, q));
                }
    }
    reported(m.fock_contraction, "sum of D(0) f");
    reported(m.rotation_defect, "defect of MPG-EQ-005");
    if (m.species_theta)
        reported(*m.species_theta, "element of Theta between species");
}
} // namespace

template <RealScalar R> std::vector<SpinCounts> spin_counts(const SpinReference<R>& ref) {
    fits(ref.spin_summed == (ref.method == scf::Method::rhf) &&
         ref.spins.size() == (ref.spin_summed ? 1U : 2U));
    const Index k = ref.spins.front().coefficients.rows();
    const Index n = ref.spins.front().coefficients.columns();
    std::vector<SpinCounts> out;
    for (const SpinOrbitals<R>& s : ref.spins) {
        fits(k > 0 && s.coefficients.rows() == k && s.coefficients.columns() == n && n <= k &&
             s.energies.size() == n && s.fock.rows() == n && s.fock.columns() == n &&
             s.occupied >= 0 && s.occupied <= n &&
             (s.labels.empty() || std::ssize(s.labels) == n) &&
             std::ssize(s.frozen) + std::ssize(s.active) == s.occupied);
        std::vector<int> seen(static_cast<std::size_t>(s.occupied));
        for (const auto* list : {&s.frozen, &s.active}) {
            fits(std::ranges::is_sorted(*list));
            for (const Index i : *list)
                fits(i >= 0 && i < s.occupied && ++seen[static_cast<std::size_t>(i)] == 1);
        }
        out.push_back({s.occupied, std::ssize(s.active), n - s.occupied});
    }
    return out;
}

Index kept_elements(std::span<const SpinCounts> spins, KeptAmplitudes amplitudes) {
    if (amplitudes == KeptAmplitudes::none)
        return 0;
    std::array<Index, 2> x{};
    for (std::size_t s = 0; s < spins.size(); ++s)
        x[s] = product(amplitudes == KeptAmplitudes::occupied ? spins[s].occupied : spins[s].active,
                       spins[s].virtuals);
    return add(add(product(x[0], x[0]), product(x[1], x[1])), product(x[0], x[1]));
}

Mp2DensityPlan plan_densities(Index k, std::span<const SpinCounts> spins, KeptAmplitudes amplitudes,
                              Index slot) {
    const Index kept = kept_elements(spins, amplitudes);
    Index arrays = 0;
    const Index square = product(k, k);
    for (const SpinCounts& t : spins) {
        if (!active(t))
            continue;
        const Index two = product(t.virtuals, square);
        Index rest = product(k, square);
        for (const SpinCounts& s : spins)
            if (active(s))
                rest = std::max(rest, product(t.virtuals, add(product(add(s.virtuals, s.active), k),
                                                              product(s.active, s.virtuals))));
        arrays = std::max(arrays, add(two, rest));
    }
    return {product(kept, slot), product(add(kept, arrays), slot)};
}

template <RealScalar R>
Mp2Densities<R> densities(const SpinReference<R>& ref, const scf::ScfProblem<R>& problem,
                          KeptAmplitudes amplitudes, Index limit) {
    const std::vector<SpinCounts> count = spin_counts(ref);
    const Index k = ref.spins.front().coefficients.rows();
    const Index n = ref.spins.front().coefficients.columns();
    fits(problem.eri_shape == std::array<Index, 4>{k, k, k, k} &&
         std::ssize(problem.eri) == product(product(k, k), product(k, k)));
    const Mp2DensityPlan plan = plan_densities(k, count, amplitudes, stored_bytes<R>());
    if (limit < plan.peak_bytes)
        throw Error(ErrorKind::invalid_input,
                    "MP2 densities phase needs at least " + std::to_string(plan.peak_bytes) +
                        " bytes",
                    "mp2.memory_mib");

    const bool closed = ref.spin_summed;
    Mp2Densities<R> out;
    out.spin_summed = closed;
    out.kept = amplitudes;
    Kept<R> kept{amplitudes, out.amplitudes};
    if (amplitudes != KeptAmplitudes::none) {
        for (const SpinCounts& s : count)
            kept.reserve(s, s);
        if (!closed)
            kept.reserve(count[0], count[1]);
    }
    std::vector<Spin<R>> spins;
    for (std::size_t s = 0; s < count.size(); ++s)
        spins.emplace_back(ref.spins[s], count[s]);
    const auto name = [&](std::size_t s) -> std::string {
        return closed ? "closed-shell" : spin_names[s];
    };
    // MP2-EQ-012. RHF and UHF have no singles by definition, MPG-AS-001.
    if (ref.method == scf::Method::rohf)
        for (std::size_t at = 0; at < 2; ++at) {
            Spin<R>& s = spins[at];
            s.singles = Matrix<R>(s.count.active, s.count.virtuals);
            for (Index a = 0; a < s.count.virtuals; ++a)
                for (Index i = 0; i < s.count.active; ++i) {
                    const R delta = s.level(i) - s.particle_level(a);
                    s.singles(i, a) = s.set.fock(s.hole(i), s.count.occupied + a) / delta;
                    if (!math::is_finite(delta) || !math::is_finite(s.singles(i, a)))
                        failure("densities: nonfinite " + name(at) +
                                " single amplitude (i,a)=" + std::to_string(s.hole(i)) + "," +
                                std::to_string(s.count.occupied + a));
                    weigh(out.sums, R(1), s.singles(i, a), delta);
                }
        }
    for (std::size_t tau = 0; tau < spins.size(); ++tau)
        if (active(spins[tau].count))
            second_holes<R>(problem.eri, spins, tau, closed, kept, out.sums);

    for (std::size_t at = 0; at < spins.size(); ++at) {
        Spin<R>& s = spins[at];
        const auto [occupied, o, v] = s.count;
        if (s.singles.rows() > 0 && v > 0) {
            Matrix<R> ij(o, o), ab(v, v);
            linalg::multiply(none, transpose, R(-1), s.singles, s.singles, R(0), ij);
            linalg::multiply(transpose, none, R(1), s.singles, s.singles, R(0), ab);
            s.dij.add(ij);
            s.dab.add(ab);
        }
        require_finite<R>(s.dij.value, name(at), "D(0)");
        require_finite<R>(s.dab.value, name(at), "D(0)");
        require_finite<R>(s.theta_i.value, name(at), "Theta");
        require_finite<R>(s.theta_a.value, name(at), "Theta");
        // Back to the numbers of all orbitals. The products need not be symmetric in the last
        // digit; both triangles get the middle of the two values.
        Matrix<R> d(n, n), theta(k, n);
        const auto symmetric = [&](const Matrix<R>& from, auto&& place) {
            for (Index q = 0; q < from.columns(); ++q)
                for (Index p = 0; p <= q; ++p) {
                    const R middle = from(p, q) + (from(q, p) - from(p, q)) / R(2);
                    d(place(p), place(q)) = d(place(q), place(p)) = middle;
                }
        };
        const auto particle = [first = occupied](Index a) -> Index { return first + a; };
        symmetric(s.dij.value, [&](Index i) { return s.hole(i); });
        symmetric(s.dab.value, particle);
        for (Index m = 0; m < k; ++m) {
            for (Index i = 0; i < o; ++i)
                theta(m, s.hole(i)) = s.theta_i.value(m, i);
            for (Index a = 0; a < v; ++a)
                theta(m, particle(a)) = s.theta_a.value(m, a);
        }
        if (ref.method == scf::Method::rohf) {
            Matrix<R> singles(occupied, v);
            for (Index a = 0; a < v; ++a)
                for (Index i = 0; i < o; ++i)
                    singles(s.hole(i), a) = d(s.hole(i), particle(a)) = d(particle(a), s.hole(i)) =
                        s.singles(i, a);
            out.singles.push_back(std::move(singles));
        }
        out.correction.push_back(std::move(d));
        out.theta.push_back(std::move(theta));
    }
    measure(ref, out);
    return out;
}
} // namespace detail

template <RealScalar R> void RootOfSquares<R>::add(const R& weight, const R& x) {
    const R size = math::abs(x);
    if (size == R(0))
        return;
    if (scale < size) {
        const R ratio = scale / size;
        sum = weight + sum * ratio * ratio;
        scale = size;
    } else {
        const R ratio = size / scale;
        sum += weight * ratio * ratio;
    }
}
template <RealScalar R> R RootOfSquares<R>::root() const { return scale * math::sqrt(sum); }

template <RealScalar R>
Mp2DensityPlan plan_mp2_densities(const SpinReference<R>& ref, KeptAmplitudes amplitudes) {
    const std::vector<detail::SpinCounts> count = detail::spin_counts(ref);
    return detail::plan_densities(ref.spins.front().coefficients.rows(), count, amplitudes,
                                  stored_bytes<R>());
}

template <RealScalar R>
Mp2Densities<R> mp2_densities(const SpinReference<R>& ref, const scf::ScfProblem<R>& problem,
                              const Mp2DensityOptions& options) {
    const Index limit = detail::memory_bytes(options.memory_mib);
    return detail::densities(ref, problem, options.amplitudes, limit);
}

#define MAHOQC_INSTANTIATE_DENSITIES(Real)                                                         \
    template struct RootOfSquares<Real>;                                                           \
    template std::vector<detail::SpinCounts> detail::spin_counts<Real>(                            \
        const SpinReference<Real>&);                                                               \
    template Mp2Densities<Real> detail::densities<Real>(                                           \
        const SpinReference<Real>&, const scf::ScfProblem<Real>&, KeptAmplitudes, Index);          \
    template Mp2DensityPlan plan_mp2_densities<Real>(const SpinReference<Real>&, KeptAmplitudes);  \
    template Mp2Densities<Real> mp2_densities<Real>(                                               \
        const SpinReference<Real>&, const scf::ScfProblem<Real>&, const Mp2DensityOptions&)
MAHOQC_INSTANTIATE_DENSITIES(std::type_identity_t<Binary32>);
MAHOQC_INSTANTIATE_DENSITIES(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_INSTANTIATE_DENSITIES(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_INSTANTIATE_DENSITIES(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_INSTANTIATE_DENSITIES
} // namespace mahoqc::posthf

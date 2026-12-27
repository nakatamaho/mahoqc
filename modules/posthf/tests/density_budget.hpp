#ifndef MAHOQC_POSTHF_TESTS_DENSITY_BUDGET_HPP
#define MAHOQC_POSTHF_TESTS_DENSITY_BUDGET_HPP

// The scales of docs/verification/mp2-gradients.md, "Budgets of part A", from the orbitals and
// levels of a reference, and the comparisons that use them. The integrals are transformed by
// sums of their own.

#include "builder_check.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/posthf/mp2_densities.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace mahoqc::posthf::test {
using linalg::Matrix;

inline void check(bool ok, const std::string& what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <RealScalar R> R whole(Index i) { return math::from_integer<R>(i); }

// Naive sums, so that no product of the program is used.
template <RealScalar R> Matrix<R> product(const Matrix<R>& a, const Matrix<R>& b) {
    Matrix<R> c(a.rows(), b.columns());
    for (Index q = 0; q < c.columns(); ++q)
        for (Index r = 0; r < b.rows(); ++r)
            for (Index p = 0; p < c.rows(); ++p)
                c(p, q) += a(p, r) * b(r, q);
    return c;
}
template <RealScalar R> Matrix<R> transposed(const Matrix<R>& a) {
    Matrix<R> t(a.columns(), a.rows());
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            t(q, p) = a(p, q);
    return t;
}
template <RealScalar R> Matrix<R> magnitudes(const Matrix<R>& a) {
    Matrix<R> m(a.rows(), a.columns());
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            m(p, q) = math::abs(a(p, q));
    return m;
}
// The columns [from, to) of a, zero elsewhere.
template <RealScalar R> Matrix<R> columns(const Matrix<R>& a, Index from, Index to) {
    Matrix<R> part(a.rows(), a.columns());
    for (Index q = from; q < to; ++q)
        for (Index p = 0; p < a.rows(); ++p)
            part(p, q) = a(p, q);
    return part;
}
template <RealScalar R> Matrix<R> sum(const Matrix<R>& a, const Matrix<R>& b) {
    Matrix<R> c = a.clone();
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            c(p, q) += b(p, q);
    return c;
}

// Scales for each set of a reference, without the factor 64 K e L / gamma.
template <RealScalar R> struct Scales {
    R factor{};  // 64 K e L / gamma; zero if no gap exists
    R largest{}; // M
    std::vector<Matrix<R>> d, theta;
    std::array<R, 2> single{}, doubles{}; // A_x: with 64 K e M, and with theta_0
};

// (mu p|j b) for all functions mu, the columns `p` of `c` and an active hole j and a particle b
// of `t`, at [mu + K (p + P (b + V j))].
template <RealScalar R>
std::vector<R> half_transformed(std::span<const R> eri, const Matrix<R>& c,
                                const SpinOrbitals<R>& t) {
    const Index k = c.rows(), n = c.columns(), v = n - t.occupied, o = std::ssize(t.active);
    std::vector<R> out(static_cast<std::size_t>(k * n * v * o));
    std::vector<R> one(static_cast<std::size_t>(k * k * k));
    for (Index j = 0; j < o; ++j) {
        const Index hole = t.active[static_cast<std::size_t>(j)];
        std::ranges::fill(one, R(0));
        for (Index s = 0; s < k; ++s)
            for (Index r = 0; r < k; ++r)
                for (Index x = 0; x < k * k; ++x)
                    one[static_cast<std::size_t>(x + k * k * s)] +=
                        eri[static_cast<std::size_t>(x + k * k * (r + k * s))] *
                        t.coefficients(r, hole);
        for (Index b = 0; b < v; ++b) {
            Matrix<R> two(k, k);
            for (Index s = 0; s < k; ++s)
                for (Index y = 0; y < k; ++y)
                    for (Index x = 0; x < k; ++x)
                        two(x, y) += one[static_cast<std::size_t>(x + k * (y + k * s))] *
                                     t.coefficients(s, t.occupied + b);
            const Matrix<R> three = product(two, c);
            for (Index p = 0; p < n; ++p)
                for (Index x = 0; x < k; ++x)
                    out[static_cast<std::size_t>(x + k * (p + n * (b + v * j)))] = three(x, p);
        }
    }
    return out;
}

// `condition` is that of the retained overlap.
template <RealScalar R>
Scales<R> scales(const SpinReference<R>& ref, std::span<const R> eri, const R& condition) {
    const Index k = ref.spins.front().coefficients.rows(), n = ref.spins.front().fock.rows();
    Scales<R> out;
    R level(1);
    std::optional<R> gap;
    const auto narrow = [&](const R& low, const R& high) {
        const R g = high - low;
        check(g > R(0), "scales: a gap that is not positive");
        gap = gap ? math::min(*gap, g) : g;
    };
    for (const auto& s : ref.spins) {
        for (Index p = 0; p < n; ++p)
            level = math::max(level, R(math::abs(s.energies(p))));
        for (Index i = 0; i < s.occupied; ++i)
            for (Index a = s.occupied; a < n; ++a)
                narrow(s.energies(i), s.energies(a));
        for (const Index m : s.frozen)
            for (const Index i : s.active)
                narrow(s.energies(m), s.energies(i));
    }
    out.largest = level;
    for (const R& x : eri)
        out.largest = math::max(out.largest, R(math::abs(x)));
    const R unit = R(64) * whole<R>(k) * scalar_traits<R>::epsilon(), big = out.largest;
    if (gap)
        out.factor = unit * level / *gap;
    const R wide = math::max(R(R(64) * whole<R>(k)), condition) * scalar_traits<R>::epsilon();
    const std::array<R, 2> allowed{R(unit * big), R(wide * big)};
    const R theta0 = allowed[1];

    const bool summed = ref.spin_summed;
    const std::size_t sets = ref.spins.size();
    for (std::size_t sigma = 0; sigma < sets; ++sigma) {
        const auto& s = ref.spins[sigma];
        const Index first = s.occupied, v = n - first, o = std::ssize(s.active);
        Matrix<R> d(n, n), theta(k, n);
        const auto hole = [&](Index i) { return s.active[static_cast<std::size_t>(i)]; };
        // For a closed shell both spins of the pair j, b, with the same orbitals.
        for (std::size_t tau = 0; tau < 2; ++tau) {
            const auto& t = ref.spins[summed ? 0 : tau];
            const bool equal = summed ? tau == 0 : sigma == tau;
            const Index u = n - t.occupied, m = std::ssize(t.active);
            const R twice(summed ? 2 : 1); // of the two spins of the first pair
            const std::vector<R> g = half_transformed<R>(eri, s.coefficients, t);
            const auto row = [&](Index mu, Index p, Index j, Index b) -> const R& {
                return g[static_cast<std::size_t>(mu + k * (p + n * (b + u * j)))];
            };
            // Numerator and denominator over i, a for this j, b.
            const auto integral = [&](Index i, Index a, Index j, Index b) -> R {
                R x(0);
                for (Index mu = 0; mu < k; ++mu)
                    x += s.coefficients(mu, hole(i)) * row(mu, first + a, j, b);
                return x;
            };
            std::vector<R> b_all, b0_all;
            const auto at = [&](Index i, Index a, Index j, Index b) -> std::size_t {
                return static_cast<std::size_t>(i + o * (a + v * (j + m * b)));
            };
            b_all.assign(static_cast<std::size_t>(o * v * m * u), R(0));
            b0_all = b_all;
            std::vector<R> x_all = b_all;
            for (Index b = 0; b < u; ++b)
                for (Index j = 0; j < m; ++j)
                    for (Index a = 0; a < v; ++a)
                        for (Index i = 0; i < o; ++i)
                            x_all[at(i, a, j, b)] = integral(i, a, j, b);
            for (Index b = 0; b < u; ++b)
                for (Index j = 0; j < m; ++j)
                    for (Index a = 0; a < v; ++a)
                        for (Index i = 0; i < o; ++i) {
                            if (equal && (i == j || a == b))
                                continue; // no double, no contribution
                            const Index second = t.active[static_cast<std::size_t>(j)];
                            const R delta =
                                math::abs(R(s.energies(hole(i)) + t.energies(second) -
                                            s.energies(first + a) - t.energies(t.occupied + b)));
                            R x = x_all[at(i, a, j, b)];
                            if (equal)
                                x -= x_all[at(i, b, j, a)];
                            x = math::abs(x);
                            b_all[at(i, a, j, b)] = (x + theta0) / delta;
                            b0_all[at(i, a, j, b)] = big / delta;
                            // Every order of equal spins, once for each spin of the pair; of the
                            // opposite spins one order.
                            if (equal || sigma == 0)
                                for (std::size_t kind = 0; kind < 2; ++kind)
                                    out.doubles[kind] += (equal ? R(twice / R(4)) : R(1)) *
                                                         (x + allowed[kind]) * big / delta;
                        }
            const R weight = twice * (equal ? R(R(1) / R(2)) : R(1));
            for (Index b = 0; b < u; ++b)
                for (Index j = 0; j < m; ++j) {
                    const auto pair = [&](Index i, Index a, Index i2, Index a2) -> R {
                        const std::size_t x = at(i, a, j, b), y = at(i2, a2, j, b);
                        return weight * (b0_all[x] * b_all[y] + b_all[x] * b0_all[y]);
                    };
                    for (Index a = 0; a < v; ++a)
                        for (Index i = 0; i < o; ++i) {
                            for (Index i2 = 0; i2 < o; ++i2)
                                d(hole(i), hole(i2)) += pair(i, a, i2, a);
                            for (Index a2 = 0; a2 < v; ++a2)
                                d(first + a, first + a2) += pair(i, a, i, a2);
                            const std::size_t x = at(i, a, j, b);
                            if (b0_all[x] == R(0))
                                continue;
                            for (Index mu = 0; mu < k; ++mu) {
                                const auto term = [&](Index p) -> R {
                                    return R(2) * twice *
                                           (b0_all[x] * (math::abs(row(mu, p, j, b)) + theta0) +
                                            b_all[x] * big);
                                };
                                theta(mu, hole(i)) += term(first + a);
                                theta(mu, first + a) += term(hole(i));
                            }
                        }
                }
        }
        if (ref.method == scf::Method::rohf) {
            Matrix<R> x(o, v), x0(o, v);
            for (Index a = 0; a < v; ++a)
                for (Index i = 0; i < o; ++i) {
                    const R delta = math::abs(R(s.energies(first + a) - s.energies(hole(i))));
                    const R f = math::abs(s.fock(hole(i), first + a));
                    x(i, a) = (f + theta0) / delta;
                    x0(i, a) = big / delta;
                    d(hole(i), first + a) += x0(i, a);
                    d(first + a, hole(i)) += x0(i, a);
                    for (std::size_t kind = 0; kind < 2; ++kind)
                        out.single[kind] += (f + allowed[kind]) * big / delta;
                }
            for (Index a = 0; a < v; ++a)
                for (Index i = 0; i < o; ++i) {
                    for (Index j = 0; j < o; ++j)
                        d(hole(i), hole(j)) += x0(i, a) * x(j, a) + x(i, a) * x0(j, a);
                    for (Index b = 0; b < v; ++b)
                        d(first + a, first + b) += x0(i, a) * x(i, b) + x(i, a) * x0(i, b);
                }
        }
        out.d.push_back(std::move(d));
        out.theta.push_back(std::move(theta));
    }
    return out;
}

// The largest share of its budget that each kind of comparison takes.
template <RealScalar R> struct Shares {
    std::map<std::string, R> worst;

    void at_most(const std::string& kind, const R& value, const R& limit, const std::string& what) {
        const R off = math::abs(value);
        check(math::is_finite(limit) && off <= limit, what + ", " + kind + ": off by " +
                                                          format_decimal(off) + ", budget " +
                                                          format_decimal(limit));
        R& share = worst[kind];
        if (limit > R(0))
            share = math::max(share, R(off / limit));
    }
    void matrices(const std::string& kind, const Matrix<R>& a, const Matrix<R>& b,
                  const Matrix<R>& scale, const R& factor, const std::string& what) {
        check(a.rows() == b.rows() && a.columns() == b.columns() && a.rows() == scale.rows() &&
                  a.columns() == scale.columns(),
              what + ": shapes of " + kind);
        for (Index q = 0; q < a.columns(); ++q)
            for (Index p = 0; p < a.rows(); ++p)
                at_most(kind, R(a(p, q) - b(p, q)), R(factor * scale(p, q)),
                        what + " (" + std::to_string(p) + "," + std::to_string(q) + ")");
    }
    void print(const std::string& title) const {
        std::cout << scalar_traits<R>::precision() << " bits, " << title
                  << ", largest share of the budget:";
        for (const auto& [kind, share] : worst)
            std::cout << "  " << kind << ' ' << format_decimal(math::convert<Binary32>(share));
        std::cout << '\n';
    }
};

// D(0) and the two parts of Theta C^T over the functions, for each set.
template <RealScalar R> struct OverFunctions {
    Matrix<R> d, theta_occupied, theta_virtual;
};
template <RealScalar R>
OverFunctions<R> over_functions(const Matrix<R>& d, const Matrix<R>& theta, const Matrix<R>& c,
                                Index occupied) {
    const Matrix<R> t = transposed(c);
    return {product(product(c, d), t), product(columns(theta, 0, occupied), t),
            product(columns(theta, occupied, theta.columns()), t)};
}
template <RealScalar R>
void compare(Shares<R>& shares, const OverFunctions<R>& a, const OverFunctions<R>& b,
             const OverFunctions<R>& scale, const R& factor, const std::string& what) {
    shares.matrices("D(0)", a.d, b.d, scale.d, factor, what);
    shares.matrices("Theta-occupied", a.theta_occupied, b.theta_occupied, scale.theta_occupied,
                    factor, what);
    shares.matrices("Theta-virtual", a.theta_virtual, b.theta_virtual, scale.theta_virtual, factor,
                    what);
}

// The reported values against the same sums formed here from the returned matrices, set by set.
// Budget: the rounding of these sums alone. The trace of D(0) is zero for every input, so that
// only its last digits can show that it was measured: it is the plain sum in ascending order.
template <RealScalar R>
void reported(Shares<R>& shares, const SpinReference<R>& ref, const Mp2Densities<R>& x,
              const std::string& what) {
    const Mp2DensityValues<R>& m = x.measured;
    const R unit =
        R(64) * whole<R>(ref.spins.front().coefficients.rows()) * scalar_traits<R>::epsilon();
    const auto near = [&](const R& value, const R& own, const R& size) {
        shares.at_most("reported", R(value - own), R(unit * size), what);
    };
    if (ref.spin_summed)
        check(m.trace[1] == R(0) && m.theta_occupied[1] == R(0) && m.theta_virtual[1] == R(0),
              what + ": a reported value of the second spin");
    R contraction(0), contraction_size(0), defect(0), defect_size(0), between(0), between_theta(0),
        theta_size(0);
    for (std::size_t set = 0; set < ref.spins.size(); ++set) {
        const SpinOrbitals<R>& s = ref.spins[set];
        const Index n = s.fock.rows();
        const Matrix<R>& d = x.correction[set];
        const Matrix<R> c = transposed(s.coefficients), f = magnitudes(s.fock), a = magnitudes(d),
                        theta = product(c, x.theta[set]),
                        size = product(magnitudes(c), magnitudes(x.theta[set])),
                        fd = product(s.fock, d), df = product(d, s.fock), fa = product(f, a),
                        af = product(a, f);
        R trace(0);
        std::array<R, 2> part{}, part_size{};
        for (Index p = 0; p < n; ++p) {
            const std::size_t space = p < s.occupied ? 0 : 1;
            const bool frozen = std::ranges::binary_search(s.frozen, p);
            trace += d(p, p);
            part[space] += theta(p, p);
            part_size[space] += size(p, p);
            for (Index q = 0; q < n; ++q) {
                contraction += d(p, q) * s.fock(p, q);
                contraction_size += a(p, q) * f(p, q);
                theta_size = math::max(theta_size, size(p, q));
                if (!s.labels.empty() && s.labels[static_cast<std::size_t>(p)].species !=
                                             s.labels[static_cast<std::size_t>(q)].species) {
                    between = math::max(between, a(p, q));
                    between_theta = math::max(between_theta, R(math::abs(theta(p, q))));
                }
                if ((q < s.occupied) != (p < s.occupied) || frozen ||
                    std::ranges::binary_search(s.frozen, q))
                    continue;
                defect = math::max(defect, R(math::abs(R((theta(p, q) - theta(q, p)) +
                                                         R(2) * (fd(p, q) - df(p, q))))));
                defect_size = math::max(defect_size,
                                        R(size(p, q) + size(q, p) + R(2) * (fa(p, q) + af(p, q))));
            }
        }
        check(m.trace[set] == trace, what + ": the reported trace of D(0)");
        near(m.theta_occupied[set], part[0], part_size[0]);
        near(m.theta_virtual[set], part[1], part_size[1]);
    }
    near(m.fock_contraction, contraction, contraction_size);
    near(m.rotation_defect, defect, defect_size);
    const bool labels = !ref.spins.front().labels.empty();
    check(m.species_correction.has_value() == labels && m.species_theta.has_value() == labels,
          what + ": species");
    if (labels) {
        check(*m.species_correction == between, what + ": largest element between species");
        near(*m.species_theta, between_theta, theta_size);
    }
}

// What holds for every result: exact zeros, symmetry, MPG-EQ-004 and MPG-EQ-005. `singles` and
// `doubles` are the energies of the same orbitals; `kind` 1 if mp2 left out integrals that are
// zero by symmetry.
template <RealScalar R>
void identities(Shares<R>& shares, const SpinReference<R>& ref, const Mp2Densities<R>& x,
                const Scales<R>& scale, const R& singles, const R& doubles, std::size_t kind,
                const std::string& what) {
    const bool rohf = ref.method == scf::Method::rohf;
    check(x.spin_summed == ref.spin_summed && x.correction.size() == ref.spins.size() &&
              x.theta.size() == ref.spins.size() &&
              x.singles.size() == (rohf ? ref.spins.size() : 0),
          what + ": sets");
    R occupied(0), virtuals(0), contraction(0);
    for (std::size_t set = 0; set < ref.spins.size(); ++set) {
        const auto& s = ref.spins[set];
        const Matrix<R>&d = x.correction[set], &theta = x.theta[set];
        const Index n = s.fock.rows();
        check(d.rows() == n && d.columns() == n && theta.rows() == s.coefficients.rows() &&
                  theta.columns() == n,
              what + ": shapes");
        for (const Index m : s.frozen) {
            for (Index p = 0; p < n; ++p)
                check(d(m, p) == R(0) && d(p, m) == R(0), what + ": a frozen row of D(0)");
            for (Index mu = 0; mu < theta.rows(); ++mu)
                check(theta(mu, m) == R(0), what + ": a frozen column of Theta");
        }
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                check(d(p, q) == d(q, p), what + ": D(0) is not symmetric");
                if (p < s.occupied && q >= s.occupied)
                    check(d(p, q) == (rohf ? x.singles[set](p, q - s.occupied) : R(0)),
                          what + ": the occupied-virtual block");
            }
        const Matrix<R> orbital = product(transposed(s.coefficients), theta),
                        bound = product(transposed(magnitudes(s.coefficients)), scale.theta[set]),
                        f = magnitudes(s.fock);
        const Matrix<R> fd = product(s.fock, d), df = product(d, s.fock),
                        fa = product(f, scale.d[set]), af = product(scale.d[set], f);
        const auto relation = [&](Index p, Index q) {
            const R value = (orbital(p, q) - orbital(q, p)) + R(2) * (fd(p, q) - df(p, q));
            const R limit =
                scale.factor * (bound(p, q) + bound(q, p) + R(2) * (fa(p, q) + af(p, q)));
            shares.at_most("MPG-EQ-005", value, limit, what);
        };
        for (const Index i : s.active)
            for (const Index j : s.active)
                relation(i, j);
        for (Index a = s.occupied; a < n; ++a)
            for (Index b = s.occupied; b < n; ++b)
                relation(a, b);
        R trace(0), limit(0);
        for (Index p = 0; p < n; ++p) {
            trace += d(p, p);
            limit += scale.d[set](p, p);
            for (Index q = 0; q < n; ++q)
                contraction += d(p, q) * s.fock(p, q);
        }
        shares.at_most("trace", trace, R(scale.factor * limit), what);
        occupied += x.measured.theta_occupied[set];
        virtuals += x.measured.theta_virtual[set];
    }
    const R sum = scale.single[kind] + scale.doubles[kind];
    shares.at_most("trace-of-Theta", R(occupied - R(4) * doubles), R(R(4) * scale.factor * sum),
                   what);
    shares.at_most("trace-of-Theta", R(virtuals - R(4) * doubles), R(R(4) * scale.factor * sum),
                   what);
    shares.at_most("D(0)f", R(contraction - (singles - doubles)), R(scale.factor * sum), what);
    reported(shares, ref, x, what);
}

// Two results that must have equal bits. The amplitudes are compared if both kept the same.
template <RealScalar R>
void same(const Mp2Densities<R>& a, const Mp2Densities<R>& b, const std::string& what) {
    const auto all = [&](const auto& s, const auto& t) {
        check(std::ranges::equal(s, t, same_matrix<R>), what + ": other bits");
    };
    all(a.correction, b.correction);
    all(a.theta, b.theta);
    all(a.singles, b.singles);
    if (a.kept == b.kept)
        check(std::ranges::equal(a.amplitudes, b.amplitudes,
                                 [](const auto& s, const auto& t) {
                                     return s.extents == t.extents &&
                                            same_vector(s.values, t.values);
                                 }),
              what + ": other bits of the amplitudes");
    const auto &x = a.measured, &y = b.measured;
    check(x.trace == y.trace && x.theta_occupied == y.theta_occupied &&
              x.theta_virtual == y.theta_virtual && x.fock_contraction == y.fock_contraction &&
              x.rotation_defect == y.rotation_defect &&
              x.species_correction == y.species_correction && x.species_theta == y.species_theta,
          what + ": measured values");
}
} // namespace mahoqc::posthf::test

#endif

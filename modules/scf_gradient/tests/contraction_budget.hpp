#ifndef MAHOQC_SCF_GRADIENT_TESTS_CONTRACTION_BUDGET_HPP
#define MAHOQC_SCF_GRADIENT_TESTS_CONTRACTION_BUDGET_HPP

// The scales of docs/verification/mp2-gradients.md, "Budgets of part C", formed from the numbers
// of a run in the order that is written there ("Reading of the first two rows"). All in binary64
// and in units of e, factor 64 K included. The fixture has the same numbers for its models, with
// which test_correlated_gradient.cpp compares these; molecules, turned orbitals and random weights
// have these alone. No sum of the module is used.

#include "comparison.hpp"
#include "contraction.hpp"
#include "fixture_scales.hpp"

#include "mahoqc/posthf/pair_density.hpp"

#include <array>
#include <map>
#include <memory>
#include <type_traits>

namespace mahoqc::scf_gradient::test {
using linalg::Matrix;
using linalg::Vector;
using posthf::test::check;
using response_gradient::test::convert;
using response_gradient::test::Real64;
using response_gradient::test::Table;
using response_gradient::test::table;

inline std::size_t at(Index i) { return static_cast<std::size_t>(i); }

// The ten terms in the order of their sum.
inline constexpr std::array<const char*, 10> term_names{
    "nuclear",        "one_electron", "two_electron",   "overlap",   "truncation",
    "c one_electron", "c separable",  "c nonseparable", "c overlap", "c truncation"};
using Terms = std::array<Table, 10>; // 3 x N_nuc each
inline Terms no_terms(Index atoms) {
    Terms t;
    t.fill(Table(3, atoms));
    return t;
}
template <RealScalar R> std::array<const Matrix<R>*, 10> terms_of(const CorrelatedGradient<R>& g) {
    const Gradient<R>& r = g.reference;
    return {&r.nuclear_repulsion,
            &r.one_electron,
            &r.two_electron,
            &r.overlap,
            &r.truncation,
            &g.one_electron,
            &g.two_electron_separable,
            &g.two_electron_nonseparable,
            &g.overlap,
            &g.truncation};
}

// Every member of a gradient of the reference, bit for bit.
template <RealScalar R>
bool same(const GradientDiagnostics<R>& a, const GradientDiagnostics<R>& b) {
    return a.net_force == b.net_force && a.net_torque == b.net_torque &&
           a.term_scale == b.term_scale && a.symmetry_gate == b.symmetry_gate &&
           a.symmetry_defect == b.symmetry_defect && a.torque_rule == b.torque_rule &&
           a.dropped_overlap_modes == b.dropped_overlap_modes && a.overlap_gap == b.overlap_gap &&
           a.overlap_gap_gate == b.overlap_gap_gate;
}
template <RealScalar R> bool same(const Gradient<R>& a, const Gradient<R>& b) {
    using posthf::test::same_matrix;
    return same_matrix(a.total, b.total) && same_matrix(a.nuclear_repulsion, b.nuclear_repulsion) &&
           same_matrix(a.one_electron, b.one_electron) &&
           same_matrix(a.two_electron, b.two_electron) && same_matrix(a.overlap, b.overlap) &&
           same_matrix(a.truncation, b.truncation) &&
           same_matrix(a.energy_weighted_density, b.energy_weighted_density) &&
           same(a.diagnostics, b.diagnostics) && a.warnings == b.warnings;
}

inline Table absolute(Table t) {
    for (Real64& x : t.values)
        x = math::abs(x);
    return t;
}
inline Table plus(const Table& a, const Table& b) {
    Table c = a;
    for (std::size_t i = 0; i < c.values.size(); ++i)
        c.values[i] += b.values[i];
    return c;
}
inline Table times(const Table& a, const Table& b) {
    Table c(a.rows, b.columns);
    for (Index q = 0; q < c.columns; ++q)
        for (Index r = 0; r < b.rows; ++r)
            for (Index p = 0; p < c.rows; ++p)
                c(p, q) += a(p, r) * b(r, q);
    return c;
}
inline Table scaled(Table a, Real64 factor) {
    for (Real64& x : a.values)
        x *= factor;
    return a;
}

// |t| with holes and particles of each spin and the coefficients: what the pair density is made
// of. For a closed shell one spin, and the magnitudes are those of 2 |t_ij^ab| + |t_ij^ba|.
struct AmplitudeSizes {
    bool closed = false;
    struct Spin {
        Table holes, particles; // |C| over the functions
    };
    std::vector<Spin> spins;
    // [aa, bb, ab] or [closed], rows (i, a), columns (j, b), i and j fastest.
    std::vector<Table> t;
};

// The sum of RSP-EQ-022 or RSP-EQ-023 with magnitudes, rows (mu, nu), columns (la, ka).
inline Table pair_density_size(const AmplitudeSizes& x, Index k) {
    Table out(k * k, k * k);
    const auto pairs = [&](const AmplitudeSizes::Spin& s) {
        const Index o = s.holes.columns, v = s.particles.columns;
        Table q(k * k, o * v);
        for (Index a = 0; a < v; ++a)
            for (Index i = 0; i < o; ++i)
                for (Index nu = 0; nu < k; ++nu)
                    for (Index mu = 0; mu < k; ++mu)
                        q(mu + k * nu, i + o * a) = s.holes(mu, i) * s.particles(nu, a) +
                                                    s.holes(nu, i) * s.particles(mu, a);
        return q;
    };
    const auto add = [&](const Table& left, const Table& t, const Table& right, Real64 factor,
                         bool turned) {
        const Table one = times(times(left, t), right.transposed());
        for (Index c = 0; c < k * k; ++c)
            for (Index r = 0; r < k * k; ++r)
                out(r, c) += factor * (one(r, c) + (turned ? one(c, r) : 0));
    };
    const Table first = pairs(x.spins.front());
    if (x.closed) {
        add(first, x.t[0], first, Real64(1) / 2, false);
        return out;
    }
    const Table second = pairs(x.spins.back());
    add(first, x.t[0], first, Real64(1) / 4, false);
    add(second, x.t[1], second, Real64(1) / 4, false);
    add(first, x.t[2], second, Real64(1) / 4, true);
    return out;
}

// Magnitudes of everything that is contracted, or errors in units of e in the place of the
// correlation quantities; matrices of both spins.
struct WeightSizes {
    std::array<Table, 2> p, d;
    Table omega; // sum over the spins of (|P| |F|) |P|
    Table omega_correlation;
    Table pairs; // of pair_density_size; empty without a stream
};

// Sum of |w| |I| over the places, for all terms but the nuclear one and the dropped modes. The
// overlap derivatives of both places come out as matrices for each coordinate, 3 A + d.
template <RealScalar R> struct Contraction {
    Terms terms;
    std::vector<Table> overlap, overlap_sizes; // S^(A iota), and the sum of the magnitudes
};
template <RealScalar R>
Contraction<R> sizes(const detail::BlockSource<R>& source, Index atoms, const WeightSizes& w) {
    const Index k = w.p[0].rows, shells = std::ssize(source.sizes);
    const Real64 unit = 64 * static_cast<Binary64>(k);
    Contraction<R> out{no_terms(atoms), {}, {}};
    for (Index c = 0; c < 3 * atoms; ++c) {
        out.overlap.emplace_back(k, k);
        out.overlap_sizes.emplace_back(k, k);
    }
    const Table p = plus(w.p[0], w.p[1]), d = plus(w.d[0], w.d[1]);
    std::vector<Index> first{0};
    for (const Index s : source.sizes)
        first.push_back(first.back() + s);
    const auto size = [](const R& x) -> Real64 { return math::abs(math::convert<Binary64>(x)); };
    // All ordered pairs and quartets, from the blocks of the canonical ones and their images.
    for (Index i = 0; i < shells; ++i)
        for (Index j = 0; j < shells; ++j) {
            const Index ni = source.sizes[at(i)], nj = source.sizes[at(j)], block = ni * nj;
            const auto one = source.one_electron(i, j);
            for (Index q = 0; q < nj; ++q)
                for (Index r = 0; r < ni; ++r) {
                    const Index m = first[at(i)] + r, n = first[at(j)] + q;
                    for (Index slot = 0; slot < 2; ++slot)
                        for (Index c = 0; c < 3; ++c) {
                            const std::size_t e = at(r + ni * q + block * (c + 3 * slot));
                            const Index atom = source.nuclei[at(slot == 0 ? i : j)];
                            const Real64 h =
                                size(one.kinetic_energy[e]) + size(one.nuclear_attraction[e]);
                            const Real64 s = size(one.overlap[e]);
                            out.terms[1](c, atom) += unit * p(m, n) * h;
                            out.terms[5](c, atom) += unit * d(m, n) * h;
                            out.terms[3](c, atom) += unit * w.omega(m, n) * s;
                            out.terms[8](c, atom) += unit * w.omega_correlation(m, n) * s;
                            out.overlap[at(c + 3 * atom)](m, n) +=
                                math::convert<Binary64>(one.overlap[e]);
                            out.overlap_sizes[at(c + 3 * atom)](m, n) += s;
                        }
                }
            for (Index atom = 0; atom < atoms; ++atom) {
                const auto center = source.attraction_center(i, j, atom);
                for (Index c = 0; c < 3; ++c)
                    for (Index q = 0; q < nj; ++q)
                        for (Index r = 0; r < ni; ++r) {
                            const Real64 v = size(center[at(r + ni * q + block * c)]);
                            const Index m = first[at(i)] + r, n = first[at(j)] + q;
                            out.terms[1](c, atom) += unit * p(m, n) * v;
                            out.terms[5](c, atom) += unit * d(m, n) * v;
                        }
            }
        }
    for (Index i = 0; i < shells; ++i)
        for (Index j = 0; j <= i; ++j)
            for (Index l = 0; l <= i; ++l)
                for (Index o = 0; o <= l; ++o) {
                    if (l * (l + 1) / 2 + o > i * (i + 1) / 2 + j)
                        continue;
                    const std::array<Index, 4> s{i, j, l, o};
                    const Real64 images =
                        (i != j ? 2 : 1) * (l != o ? 2 : 1) * (i != l || j != o ? 2 : 1);
                    std::array<Index, 4> n{}, f{};
                    for (std::size_t x = 0; x < 4; ++x) {
                        n[x] = source.sizes[at(s[x])];
                        f[x] = first[at(s[x])];
                    }
                    const auto block = source.repulsion(i, j, l, o);
                    const Index all = n[0] * n[1] * n[2] * n[3];
                    for (Index e = 0; e < all; ++e) {
                        const Index m = f[0] + e % n[0], nu = f[1] + e / n[0] % n[1],
                                    la = f[2] + e / n[0] / n[1] % n[2],
                                    ka = f[3] + e / n[0] / n[1] / n[2];
                        Real64 reference = p(m, nu) * p(la, ka) / 2,
                               separable = (d(m, nu) * p(la, ka) + p(m, nu) * d(la, ka)) / 2;
                        for (std::size_t x = 0; x < 2; ++x) {
                            const Table &a = w.p[x], &b = w.d[x];
                            reference += (a(m, la) * a(nu, ka) + a(m, ka) * a(nu, la)) / 4;
                            separable += (b(m, la) * a(nu, ka) + a(m, la) * b(nu, ka) +
                                          b(m, ka) * a(nu, la) + a(m, ka) * b(nu, la)) /
                                         4;
                        }
                        const Real64 rest =
                            w.pairs.rows == 0 ? Real64(0) : w.pairs(m + k * nu, la + k * ka);
                        for (std::size_t slot = 0; slot < 4; ++slot)
                            for (Index c = 0; c < 3; ++c) {
                                const Real64 v =
                                    images * unit *
                                    size(block[at(e + all * (c + 3 * static_cast<Index>(slot)))]);
                                const Index atom = source.nuclei[at(s[slot])];
                                out.terms[2](c, atom) += reference * v;
                                out.terms[6](c, atom) += separable * v;
                                out.terms[7](c, atom) += rest * v;
                            }
                    }
                }
    return out;
}

// The dropped modes, propagated from left to right with e = 2^-23.
struct Modes {
    Table retained, dropped; // columns
    std::vector<Binary64> kept_values, dropped_values;
    template <RealScalar R>
    explicit Modes(const scf::Orthogonalization<R>& x)
        : retained(table<R>(x.retained)), dropped(table<R>(x.dropped)) {
        for (Index i = 0; i < x.spectrum.size(); ++i)
            (i < dropped.columns ? dropped_values : kept_values)
                .push_back(math::convert<Binary64>(x.spectrum(i)));
    }
};
struct Carried {
    Table value, error;
};
inline Carried rounded(const Table& t, Real64 e) { return {t, scaled(absolute(t), e)}; }
inline Carried product(const Carried& a, const Carried& b, Real64 round) {
    const Table x = absolute(a.value), y = absolute(b.value);
    return {times(a.value, b.value),
            plus(plus(times(x, b.error), times(a.error, y)), scaled(times(x, y), round))};
}
// `n`: u'^T F P or u'^T M_c times u, summed over the spins at the end, with its error.
template <RealScalar R>
Table dropped_modes(const Contraction<R>& c, const Modes& modes, const Carried& n, Real64 factor) {
    const Real64 e = math::integer_power(Real64(Real64(1) / 2), Index(23)),
                 round = 64 * static_cast<Binary64>(modes.retained.rows) * e;
    const Index atoms = std::ssize(c.overlap) / 3;
    Table out(3, atoms);
    const Carried u = rounded(modes.retained, e);
    for (Index atom = 0; atom < atoms; ++atom)
        for (Index d = 0; d < 3; ++d) {
            const Table turned = modes.dropped.transposed();
            // The magnitudes of the places stand for |S| in the first product.
            const Table &s = c.overlap[at(d + 3 * atom)],
                        &sizes = c.overlap_sizes[at(d + 3 * atom)];
            const Carried left{times(turned, s), scaled(times(absolute(turned), sizes), e + round)};
            const Carried over = product(left, u, round);
            for (Index j = 0; j < modes.retained.columns; ++j)
                for (Index i = 0; i < modes.dropped.columns; ++i) {
                    const Real64 x = modes.kept_values[at(j)], y = modes.dropped_values[at(i)];
                    const Real64 b = x - y, db = e * (math::abs(x) + math::abs(y));
                    const Real64 q = math::abs(n.value(i, j) / b);
                    const Real64 dq = (n.error(i, j) + q * db) / (math::abs(b) - db) + round * q;
                    const Real64 own = math::abs(over.value(i, j));
                    out(d, atom) +=
                        factor * (q * over.error(i, j) + own * dq + round * q * own) / e;
                }
        }
    return out;
}
// The same for an error of M_c alone, in units of e.
template <RealScalar R>
Table dropped_modes_error(const Contraction<R>& c, const Modes& modes, const Table& error) {
    const Real64 e = math::integer_power(Real64(Real64(1) / 2), Index(23));
    const Index atoms = std::ssize(c.overlap) / 3;
    Table out(3, atoms);
    const Table n =
        times(times(absolute(modes.dropped).transposed(), error), absolute(modes.retained));
    for (Index atom = 0; atom < atoms; ++atom)
        for (Index d = 0; d < 3; ++d) {
            const Table over = times(times(modes.dropped.transposed(), c.overlap[at(d + 3 * atom)]),
                                     modes.retained);
            for (Index j = 0; j < modes.retained.columns; ++j)
                for (Index i = 0; i < modes.dropped.columns; ++i) {
                    const Real64 x = modes.kept_values[at(j)], y = modes.dropped_values[at(i)];
                    out(d, atom) += n(i, j) * math::abs(over(i, j)) /
                                    (math::abs(x - y) - e * (math::abs(x) + math::abs(y)));
                }
        }
    return out;
}

// What a run contracts, converted. D^sigma of both spins, for RHF half of the sum twice.
struct Given {
    std::array<Table, 2> p, f, d;
    Table omega_correlation, modes_correlation; // the last one without rows at full rank
    AmplitudeSizes amplitudes;                  // no spins without a stream
    Table pairs; // the magnitudes of a pair density that is made of no amplitudes, or empty
};

// The scales of all ten terms for given matrices and amplitudes.
template <RealScalar R>
Terms given_scales(const detail::BlockSource<R>& source, const system::Molecule<R>& molecule,
                   const Given& x, const Modes& modes) {
    const Index k = x.p[0].rows, atoms = std::ssize(molecule.nuclei());
    const Real64 e = math::integer_power(Real64(Real64(1) / 2), Index(23)),
                 unit = 64 * static_cast<Binary64>(k);
    WeightSizes w;
    w.omega = Table(k, k);
    for (std::size_t s = 0; s < 2; ++s) {
        w.p[s] = absolute(x.p[s]);
        w.d[s] = absolute(x.d[s]);
        w.omega = plus(w.omega, times(times(w.p[s], absolute(x.f[s])), w.p[s]));
    }
    w.omega_correlation = absolute(x.omega_correlation);
    w.pairs = x.amplitudes.spins.empty() ? x.pairs : pair_density_size(x.amplitudes, k);
    Contraction<R> c = sizes(source, atoms, w);
    if (modes.dropped.columns > 0) {
        const Carried turned = rounded(modes.dropped.transposed(), e),
                      u = rounded(modes.retained, e);
        const Index i = modes.dropped.columns, j = modes.retained.columns;
        Carried sum{Table(i, j), Table(i, j)};
        for (std::size_t s = 0; s < 2; ++s) {
            const Carried one = product(product(product(turned, rounded(x.f[s], e), unit * e),
                                                rounded(x.p[s], e), unit * e),
                                        u, unit * e);
            sum = {plus(sum.value, one.value), plus(sum.error, one.error)};
        }
        c.terms[4] = dropped_modes(c, modes, sum, 2);
        c.terms[9] = dropped_modes(
            c, modes,
            product(product(turned, rounded(x.modes_correlation, e), unit * e), u, unit * e), 1);
    }
    // Absolute contributions of the pairs of nuclei, GRD-EQ-001.
    for (Index a = 0; a < atoms; ++a)
        for (Index b = 0; b < atoms; ++b) {
            if (a == b)
                continue;
            const auto &p = molecule.nuclei()[at(a)], &q = molecule.nuclei()[at(b)];
            std::array<Real64, 3> r{};
            Real64 square = 0;
            for (std::size_t d = 0; d < 3; ++d) {
                r[d] = math::convert<Binary64>(R(p.position[d] - q.position[d]));
                square += r[d] * r[d];
            }
            const Real64 charges =
                static_cast<Binary64>(p.atomic_number) * static_cast<Binary64>(q.atomic_number);
            for (std::size_t d = 0; d < 3; ++d)
                c.terms[0](static_cast<Index>(d), a) +=
                    unit * charges * math::abs(r[d]) / (square * math::sqrt(square));
        }
    return std::move(c.terms);
}

// The errors that computed matrices and amplitudes add, for errors in the places of D, Omega_c,
// M_c and |t|. Only the correlation terms are filled.
template <RealScalar R>
Terms computed_scales(const detail::BlockSource<R>& source, Index atoms, const Given& x,
                      const std::array<Table, 2>& d, const Table& omega, const Table& truncation,
                      const AmplitudeSizes& amplitudes, const Modes& modes) {
    const Index k = x.p[0].rows;
    const Real64 unit = 64 * static_cast<Binary64>(k);
    WeightSizes w;
    w.p = {absolute(x.p[0]), absolute(x.p[1])};
    w.d = d;
    w.omega = Table(k, k);
    w.omega_correlation = omega;
    if (!amplitudes.spins.empty())
        w.pairs = pair_density_size(amplitudes, k);
    Contraction<R> c = sizes(source, atoms, w);
    for (const std::size_t t : {5U, 6U, 7U, 8U}) // the errors have their own factor
        c.terms[t] = scaled(c.terms[t], 1 / unit);
    if (modes.dropped.columns > 0)
        c.terms[9] = dropped_modes_error(c, modes, truncation);
    for (const std::size_t t : {0U, 1U, 2U, 3U, 4U})
        c.terms[t] = Table(3, atoms);
    return std::move(c.terms);
}

// The same blocks, each calculated once: a budget reads all of them several times.
template <RealScalar R> detail::BlockSource<R> remembered(const detail::BlockSource<R>& source) {
    detail::BlockSource<R> out = source;
    const auto once = [](auto function) {
        return [function,
                known = std::make_shared<
                    std::map<std::vector<Index>,
                             std::invoke_result_t<decltype(function), std::vector<Index>>>>()](
                   auto... shells) {
            const std::vector<Index> key{shells...};
            const auto found = known->find(key);
            return found != known->end() ? found->second
                                         : known->emplace(key, function(key)).first->second;
        };
    };
    out.one_electron =
        once([source](std::vector<Index> s) { return source.one_electron(s[0], s[1]); });
    out.attraction_center =
        once([source](std::vector<Index> s) { return source.attraction_center(s[0], s[1], s[2]); });
    out.repulsion =
        once([source](std::vector<Index> s) { return source.repulsion(s[0], s[1], s[2], s[3]); });
    return out;
}

// ---- amplitudes of a run ------------------------------------------------------------------

// |t| or the error of a computed t of the active doubles, of `size(block, i, a, j, b)` with
// numbers of the active holes and of the particles; zero where there is no double.
template <RealScalar R, class Size>
AmplitudeSizes over_doubles(const posthf::SpinReference<R>& ref, Size&& size) {
    AmplitudeSizes out;
    out.closed = ref.spin_summed;
    for (const auto& s : ref.spins) {
        const Table c = absolute(table<R>(s.coefficients));
        AmplitudeSizes::Spin spin{Table(c.rows, std::ssize(s.active)),
                                  Table(c.rows, c.columns - s.occupied)};
        for (Index m = 0; m < c.rows; ++m) {
            for (Index i = 0; i < spin.holes.columns; ++i)
                spin.holes(m, i) = c(m, s.active[at(i)]);
            for (Index a = 0; a < spin.particles.columns; ++a)
                spin.particles(m, a) = c(m, s.occupied + a);
        }
        out.spins.push_back(std::move(spin));
    }
    const auto block = [&](std::size_t number, std::size_t first, std::size_t second) {
        const auto &s = out.spins[first], &t = out.spins[second];
        const Index o = s.holes.columns, v = s.particles.columns, p = t.holes.columns,
                    u = t.particles.columns;
        Table all(o * v, p * u);
        for (Index b = 0; b < u; ++b)
            for (Index j = 0; j < p; ++j)
                for (Index a = 0; a < v; ++a)
                    for (Index i = 0; i < o; ++i) {
                        if (!out.closed && first == second && (i == j || a == b))
                            continue;
                        all(i + o * a, j + p * b) = size(number, i, a, j, b);
                    }
        out.t.push_back(std::move(all));
    };
    block(0, 0, 0);
    if (!out.closed) {
        block(1, 1, 1);
        block(2, 0, 1);
        return out;
    }
    const Table bare = out.t[0];
    const Index o = out.spins[0].holes.columns, v = out.spins[0].particles.columns;
    for (Index b = 0; b < v; ++b)
        for (Index j = 0; j < o; ++j)
            for (Index a = 0; a < v; ++a)
                for (Index i = 0; i < o; ++i)
                    out.t[0](i + o * a, j + o * b) =
                        2 * bare(i + o * a, j + o * b) + bare(i + o * b, j + o * a);
    return out;
}
template <RealScalar R>
AmplitudeSizes amplitude_sizes(const posthf::SpinReference<R>& ref,
                               const posthf::Mp2Densities<R>& x) {
    const bool padded = x.kept == posthf::KeptAmplitudes::occupied;
    return over_doubles(ref, [&](std::size_t block, Index i, Index a, Index j, Index b) -> Real64 {
        const std::size_t first = block == 1 ? 1 : 0,
                          second = block == 0 ? 0 : ref.spins.size() - 1;
        const auto hole = [&](std::size_t s, Index h) {
            return padded ? ref.spins[s].active[at(h)] : h;
        };
        return math::abs(
            math::convert<Binary64>(x.amplitudes[block](hole(first, i), a, hole(second, j), b)));
    });
}
// 64 K (L / gamma) M / |Delta|, the budget of part A for a computed double, in units of e.
template <RealScalar R>
AmplitudeSizes amplitude_errors(const posthf::SpinReference<R>& ref, std::span<const R> eri) {
    Real64 level = 1, largest = 0;
    std::optional<Binary64> gap;
    const auto narrow = [&](const R& low, const R& high) {
        const Real64 g = math::convert<Binary64>(R(high - low));
        gap = gap ? std::min(*gap, g) : g;
    };
    for (const auto& s : ref.spins) {
        for (Index p = 0; p < s.energies.size(); ++p)
            level = std::max(level, math::abs(math::convert<Binary64>(s.energies(p))));
        for (Index i = 0; i < s.occupied; ++i)
            for (Index a = s.occupied; a < s.energies.size(); ++a)
                narrow(s.energies(i), s.energies(a));
        for (const Index m : s.frozen)
            for (const Index i : s.active)
                narrow(s.energies(m), s.energies(i));
    }
    for (const R& x : eri)
        largest = std::max(largest, math::abs(math::convert<Binary64>(x)));
    largest = std::max(largest, level);
    const Real64 k = static_cast<Binary64>(ref.spins.front().coefficients.rows());
    const Real64 factor = gap ? 64 * k * level / *gap * largest : Real64(0);
    return over_doubles(ref, [&](std::size_t block, Index i, Index a, Index j, Index b) -> Real64 {
        const posthf::SpinOrbitals<R>&s = ref.spins[block == 1 ? 1 : 0],
              &t = ref.spins[block == 0 ? 0 : ref.spins.size() - 1];
        const R delta = s.energies(s.active[at(i)]) + t.energies(t.active[at(j)]) -
                        s.energies(s.occupied + a) - t.energies(t.occupied + b);
        return factor / math::abs(math::convert<Binary64>(delta));
    });
}

} // namespace mahoqc::scf_gradient::test

#endif

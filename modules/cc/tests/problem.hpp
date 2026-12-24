#ifndef MAHOQC_CC_TESTS_PROBLEM_HPP
#define MAHOQC_CC_TESTS_PROBLEM_HPP

// Everything a residual depends on, from the fixture or from small integers, and
// the bound under which its evaluation is exact.

#include "spin_orbital.hpp"

namespace mahoqc::cc::test {

template <typename Scalar> linalg::Tensor4<Scalar> copy(const linalg::Tensor4<Scalar>& a) {
    linalg::Tensor4<Scalar> b(a.dimension(0), a.dimension(1), a.dimension(2), a.dimension(3));
    std::copy_n(a.data(), a.size(), b.data());
    return b;
}

template <typename Scalar> struct Problem {
    using Real = typename scalar_traits<Scalar>::real_type;
    using Input = typename SpinOrbitals<Scalar>::Input;

    linalg::Matrix<Scalar> h;
    linalg::Tensor4<Scalar> w;
    Input orbitals; // per spin the frozen, the other occupied, the virtual orbitals
    Amplitudes<Scalar> t;
    Real nuclear{};

    std::span<const Scalar> eri() const { return {w.data(), static_cast<std::size_t>(w.size())}; }

    ReferenceSpace<Scalar> space(const ContractionBackend<Scalar>& backend) const {
        const Index n = h.rows();
        ReferenceSpace<Scalar> r;
        for (std::size_t s = 0; s < 2; ++s) {
            const auto part = [&](Index from, Index to) {
                linalg::Matrix<Scalar> m(n, to - from);
                for (Index p = from; p < to; ++p) {
                    for (Index mu = 0; mu < n; ++mu) {
                        m(mu, p - from) = orbitals.c[s](mu, p);
                    }
                }
                return m;
            };
            const Index o = orbitals.occupied[s], core = orbitals.frozen[s];
            r.spins[s].occupied = part(core, o);
            r.spins[s].virtuals = part(o, orbitals.c[s].columns());
            r.spins[s].frozen_density = linalg::Matrix<Scalar>(n, n);
            add_density(part(0, core), r.spins[s].frozen_density);
        }
        complete(r, h, backend, nuclear);
        return r;
    }

    SpinOrbitals<Scalar> definition() const { return {orbitals, h, w, t, false}; }

    // The residual by CC-EQ-008 and CC-EQ-009.
    Amplitudes<Scalar> omega() const {
        Amplitudes<Scalar> r(t.counts(alpha), t.counts(beta));
        definition().fill(r, orbitals.occupied, orbitals.frozen);
        return r;
    }
};

// |re| + |im|, which is submultiplicative and bounds both parts of every partial
// sum of a complex product.
template <typename Scalar> Real64 size_of(const Scalar& x) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return size_of(x.real()) + size_of(x.imag());
    } else {
        return math::abs(math::convert<Real64>(x));
    }
}

// The largest partial sum in the evaluation of a problem, times two for the
// factors one half: the definition with every number replaced by its size, every
// sign by plus and every factor below one by one. The terms of the spin blocks,
// of the energy and of the half-transformed arrays are among those of these sums,
// the latter because every AO function has a coefficient of size at least one in
// some orbital of the list, which is tested.
template <typename Scalar> Real64 largest_sum(const Problem<Scalar>& p) {
    const auto sizes = [](const linalg::Matrix<Scalar>& m) {
        linalg::Matrix<Real64> r(m.rows(), m.columns());
        for (Index j = 0; j < m.columns(); ++j) {
            for (Index i = 0; i < m.rows(); ++i) {
                r(i, j) = size_of(m(i, j));
            }
        }
        return r;
    };
    const auto h = sizes(p.h);
    linalg::Tensor4<Real64> w(h.rows(), h.rows(), h.rows(), h.rows());
    for (Index k = 0; k < w.size(); ++k) {
        w.data()[k] = size_of(p.w.data()[k]);
    }
    const typename SpinOrbitals<Real64>::Input orbitals{
        {sizes(p.orbitals.c[0]), sizes(p.orbitals.c[1])}, p.orbitals.occupied, p.orbitals.frozen};
    for (Index mu = 0; mu < h.rows(); ++mu) {
        Real64 most = 0;
        for (const auto& c : orbitals.c) {
            for (Index q = 0; q < c.columns(); ++q) {
                most = std::max(most, c(mu, q));
            }
        }
        check(most >= 1, "bound: an AO function without a large coefficient");
    }
    Amplitudes<Real64> t(p.t.counts(alpha), p.t.counts(beta)),
        r(p.t.counts(alpha), p.t.counts(beta));
    for (const Spin s : {alpha, beta}) {
        const auto& from = p.t.singles(s);
        for (Index i = 0; i < from.columns(); ++i) {
            for (Index a = 0; a < from.rows(); ++a) {
                t.singles(s)(a, i) = size_of(from(a, i));
            }
        }
        for (const Spin u : {alpha, beta}) {
            if (s == beta && u == alpha) {
                continue;
            }
            for (Index k = 0; k < p.t.doubles(s, u).size(); ++k) {
                t.doubles(s, u).data()[k] = size_of(p.t.doubles(s, u).data()[k]);
            }
        }
    }
    const SpinOrbitals<Real64> sums(orbitals, h, w, t, true);
    sums.fill(r, orbitals.occupied, orbitals.frozen);
    // The energy of the reference is evaluated as half of (h + F) D.
    Real64 most = std::max(sums.largest(), 2 * sums.energy() + size_of(p.nuclear));
    compare(r, r, [&](const char*, Real64 x, Real64) { most = std::max(most, x); });
    return 2 * most;
}

// Bits after the binary point of the elements, for data with few of them.
template <typename Scalar> int fraction_bits(std::span<const Scalar> all) {
    int bits = 0;
    const auto look = [&bits](Real64 x) {
        for (int k = 0; k < bits; ++k) {
            x *= 2;
        }
        for (; x != math::floor(x); x *= 2) {
            ++bits;
        }
    };
    for (const Scalar& x : all) {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            look(math::convert<Real64>(x.real()));
            look(math::convert<Real64>(x.imag()));
        } else {
            look(math::convert<Real64>(x));
        }
    }
    return bits;
}

// Bits of an integer type that would hold every partial sum: the bound in units
// of the last place of any product of one integral, eight coefficients at most
// four of which are not in the unit matrix, and four amplitudes.
template <typename Scalar> int needed_bits(const Problem<Scalar>& p) {
    const auto of_matrix = [](const linalg::Matrix<Scalar>& m) -> int {
        return fraction_bits<Scalar>({m.data(), static_cast<std::size_t>(m.rows() * m.columns())});
    };
    const int integrals = std::max(of_matrix(p.h), fraction_bits<Scalar>(p.eri()));
    const int coefficients = std::max(of_matrix(p.orbitals.c[0]), of_matrix(p.orbitals.c[1]));
    int amplitudes = 0;
    for (const Spin s : {alpha, beta}) {
        amplitudes = std::max(amplitudes, of_matrix(p.t.singles(s)));
        const auto& d = p.t.doubles(s, s);
        amplitudes = std::max(
            amplitudes, fraction_bits<Scalar>({d.data(), static_cast<std::size_t>(d.size())}));
    }
    const auto& d = p.t.doubles(alpha, beta);
    amplitudes =
        std::max(amplitudes, fraction_bits<Scalar>({d.data(), static_cast<std::size_t>(d.size())}));
    int bits = integrals + 8 * coefficients + 4 * amplitudes;
    for (Real64 x = largest_sum(p); x >= 1; x /= 2) {
        ++bits;
    }
    return bits;
}
template <typename Scalar> Problem<Scalar> problem_of(const Case& c) {
    const Embedding<Scalar> ao(c);
    return {ao.h.clone(),
            copy(ao.w),
            {{ao.columns(0, 0, c.spaces[0].n), ao.columns(1, 0, c.spaces[1].n)},
             {c.spaces[0].occupied, c.spaces[1].occupied},
             {c.spaces[0].frozen, c.spaces[1].frozen}},
            amplitudes_of<Scalar>(c, c.t1, c.t2),
            to<typename Problem<Scalar>::Real>(c.nuclear)};
}

// Arbitrary amplitudes, antisymmetric in the equal-spin blocks. An element is
// kept with probability one in `thin`, so that sums stay small.
template <typename Scalar>
Amplitudes<Scalar> random_amplitudes(OrbitalCounts a, OrbitalCounts b, std::uint32_t seed,
                                     std::uint32_t thin = 1) {
    Amplitudes<Scalar> t(a, b);
    Integers<Scalar> draw(seed);
    std::mt19937 keep(seed + 1);
    const auto next = [&] { return keep() % thin == 0 ? draw(1) : Scalar(0); };
    for (const Spin s : {alpha, beta}) {
        const auto [o, v] = t.counts(s);
        for (Index i = 0; i < o; ++i) {
            for (Index p = 0; p < v; ++p) {
                t.singles(s)(p, i) = next();
            }
        }
        auto& d = t.doubles(s, s);
        for (Index j = 0; j < o; ++j) {
            for (Index i = 0; i < j; ++i) {
                for (Index q = 0; q < v; ++q) {
                    for (Index p = 0; p < q; ++p) {
                        const Scalar x = next();
                        d(p, q, i, j) = d(q, p, j, i) = x;
                        d(q, p, i, j) = d(p, q, j, i) = -x;
                    }
                }
            }
        }
    }
    auto& d = t.doubles(alpha, beta);
    for (Index k = 0; k < d.size(); ++k) {
        d.data()[k] = next();
    }
    return t;
}

// Integers everywhere, with orbitals that are no unit vectors. No equation needs
// orthonormal orbitals: they are identities in h, the tensor and the coefficients.
template <typename Scalar>
Problem<Scalar> integer_problem(Index n, std::array<OrbitalCounts, 2> active,
                                std::array<Index, 2> frozen, std::uint32_t seed,
                                std::uint32_t thin = 1) {
    Model<Scalar> model(n, seed);
    typename Problem<Scalar>::Input orbitals;
    for (std::size_t s = 0; s < 2; ++s) {
        const Index o = frozen[s] + active[s].occupied, all = o + active[s].virtuals;
        orbitals.occupied[s] = o;
        orbitals.frozen[s] = frozen[s];
        orbitals.c[s] = linalg::Matrix<Scalar>(n, all);
        Integers<Scalar> draw(seed + 10 + static_cast<std::uint32_t>(s));
        for (Index p = 0; p < all; ++p) {
            // Two elements in a column; the second is never zero.
            orbitals.c[s](p % n, p) = Scalar(1);
            const Scalar x = draw(1);
            orbitals.c[s]((p + 1 + Index(s)) % n, p) = x == Scalar(0) ? Scalar(-1) : x;
        }
    }
    return {std::move(model.h), std::move(model.w), std::move(orbitals),
            random_amplitudes<Scalar>(active[0], active[1], seed + 20, thin), 0};
}

} // namespace mahoqc::cc::test

#endif

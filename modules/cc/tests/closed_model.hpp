#ifndef MAHOQC_CC_TESTS_CLOSED_MODEL_HPP
#define MAHOQC_CC_TESTS_CLOSED_MODEL_HPP

// The two forms of one closed-shell problem.

#include "problem.hpp"

namespace mahoqc::cc::test {

// action(a, b, i, j) for the doubles of o holes and v particles.
template <typename Action> void each_double(OrbitalCounts c, Action&& action) {
    for (Index j = 0; j < c.occupied; ++j) {
        for (Index i = 0; i < c.occupied; ++i) {
            for (Index b = 0; b < c.virtuals; ++b) {
                for (Index a = 0; a < c.virtuals; ++a) {
                    action(a, b, i, j);
                }
            }
        }
    }
}

// Both spins: the equal-spin doubles are t(a, b, i, j) - t(b, a, i, j).
template <RealScalar R> Amplitudes<R> expanded(const Amplitudes<R>& t) {
    check(t.closed_shell(), "expanded: closed shell");
    const OrbitalCounts c = t.counts(alpha);
    Amplitudes<R> r(c, c);
    const auto& d = t.doubles(alpha, beta);
    for (const Spin s : {alpha, beta}) {
        r.singles(s) = t.singles(alpha).clone();
        each_double(c, [&](Index a, Index b, Index i, Index j) {
            r.doubles(s, s)(a, b, i, j) = d(a, b, i, j) - d(b, a, i, j);
        });
    }
    std::copy_n(d.data(), d.size(), r.doubles(alpha, beta).data());
    return r;
}

// The alpha singles and the mixed doubles, which are stored as they are.
template <RealScalar R> Amplitudes<R> reduced(const Amplitudes<R>& t) {
    Amplitudes<R> r(t.counts(alpha));
    r.singles(alpha) = t.singles(alpha).clone();
    const auto& d = t.doubles(alpha, beta);
    std::copy_n(d.data(), d.size(), r.doubles(alpha, beta).data());
    return r;
}

// One set of the orbitals of a space whose spins are equal, which is tested.
template <RealScalar R> ReferenceSpace<R> reduced(const ReferenceSpace<R>& both) {
    const auto &a = both.spins[0], &b = both.spins[1];
    check(equal<R>(a.occupied.view(), b.occupied.view()) &&
              equal<R>(a.virtuals.view(), b.virtuals.view()) &&
              equal<R>(a.fock.view(), b.fock.view()) &&
              equal<R>(a.frozen_density.view(), b.frozen_density.view()),
          "reduced: the spins differ");
    ReferenceSpace<R> r;
    r.closed_shell = true;
    r.reference_energy = both.reference_energy;
    r.gap_limit = both.gap_limit;
    auto& c = r.spins[0];
    c.occupied = a.occupied.clone();
    c.virtuals = a.virtuals.clone();
    c.fock = a.fock.clone();
    c.frozen_density = a.frozen_density.clone();
    c.energies = linalg::Vector<R>(a.energies.size());
    for (Index p = 0; p < a.energies.size(); ++p) {
        c.energies(p) = a.energies(p);
    }
    return r;
}

// Arbitrary amplitudes with t(a, b, i, j) = t(b, a, j, i) only.
template <RealScalar R>
Amplitudes<R> random_closed(OrbitalCounts c, std::uint32_t seed, std::uint32_t thin = 1) {
    Amplitudes<R> t(c);
    Integers<R> draw(seed);
    std::mt19937 keep(seed + 1);
    const auto next = [&] { return keep() % thin == 0 ? draw(1) : R(0); };
    for (Index i = 0; i < c.occupied; ++i) {
        for (Index a = 0; a < c.virtuals; ++a) {
            t.singles(alpha)(a, i) = next();
        }
    }
    auto& d = t.doubles(alpha, beta);
    each_double(c, [&](Index a, Index b, Index i, Index j) {
        if (a + c.virtuals * i <= b + c.virtuals * j) {
            d(a, b, i, j) = d(b, a, j, i) = next();
        }
    });
    return t;
}

// integer_problem with the alpha orbitals for both spins, in spin blocks.
template <RealScalar R>
Problem<R> closed_problem(Index n, OrbitalCounts active, Index frozen, std::uint32_t seed,
                          std::uint32_t thin = 1) {
    auto p = integer_problem<R>(n, {active, active}, {frozen, frozen}, seed, thin);
    p.orbitals.c[1] = p.orbitals.c[0].clone();
    p.t = expanded(random_closed<R>(active, seed + 20, thin));
    return p;
}

// A closed-shell case of the fixture over one set of AO functions, which are the
// orbitals. problem_of has a set for each spin, whose records must agree.
template <RealScalar R> Problem<R> spatial_problem(const Case& c) {
    const auto& space = c.spaces[0];
    check(space.n == c.spaces[1].n && space.occupied == c.spaces[1].occupied &&
              space.frozen == c.spaces[1].frozen,
          c.name + ": the numbers of orbitals differ");
    const Index n = space.n;
    Problem<R> p{linalg::Matrix<R>(n, n),
                 linalg::Tensor4<R>(n, n, n, n),
                 {{linalg::Matrix<R>(n, n), linalg::Matrix<R>(n, n)},
                  {space.occupied, space.occupied},
                  {space.frozen, space.frozen}},
                 amplitudes_of<R>(c, c.t1, c.t2),
                 to<R>(c.nuclear)};
    for (Index q = 0; q < n; ++q) {
        p.orbitals.c[0](q, q) = p.orbitals.c[1](q, q) = R(1);
    }
    for (const auto& [k, x] : c.h) {
        p.h(k[1], k[2]) = to<R>(x);
    }
    for (const auto& [k, x] : c.eri) {
        p.w(k[2], k[3], k[4], k[5]) = p.w(k[4], k[5], k[2], k[3]) = to<R>(x);
    }
    const Problem<R> spins = problem_of<R>(c);
    for (Index q = 0; q < 2 * n; ++q) {
        for (Index r = 0; r < 2 * n; ++r) {
            const bool one = q / n == r / n;
            check(spins.h(q, r) == (one ? p.h(q % n, r % n) : R(0)), c.name + ": h of the spins");
            for (Index s = 0; one && s < 2 * n; ++s) {
                for (Index t = s / n * n; t < (s / n + 1) * n; ++t) {
                    check(spins.w(q, r, s, t) == p.w(q % n, r % n, s % n, t % n),
                          c.name + ": integrals of the spins");
                }
            }
        }
    }
    return p;
}

// Bits for every partial sum of the closed-shell equations. With s = |t| + |t'|,
// t' being the exchanged double, |t| <= s and |u| <= 2 s. The spin blocks of
// largest_sum with s for the mixed and 2 s for the equal-spin doubles contain a
// term at least as large for each product of CC-EQ-018 to CC-EQ-021: 2 (pq|rs) and
// (ps|rq) are the integrals of unlike and like spins together. C and D have a
// factor one half inside a term with another one, which is one bit more.
template <RealScalar R> int closed_bits(const Problem<R>& p) {
    const OrbitalCounts c = p.t.counts(alpha);
    Amplitudes<R> t(c, c);
    const auto& d = p.t.doubles(alpha, beta);
    for (const Spin s : {alpha, beta}) {
        t.singles(s) = p.t.singles(s).clone();
    }
    each_double(c, [&](Index a, Index b, Index i, Index j) {
        const R s = R(math::abs(d(a, b, i, j))) + R(math::abs(d(b, a, i, j)));
        t.doubles(alpha, beta)(a, b, i, j) = s;
        t.doubles(alpha, alpha)(a, b, i, j) = t.doubles(beta, beta)(a, b, i, j) = s + s;
    });
    const Problem<R> larger{p.h.clone(),
                            copy(p.w),
                            {{p.orbitals.c[0].clone(), p.orbitals.c[1].clone()},
                             p.orbitals.occupied,
                             p.orbitals.frozen},
                            std::move(t),
                            p.nuclear};
    return needed_bits(larger) + 1;
}

} // namespace mahoqc::cc::test

#endif

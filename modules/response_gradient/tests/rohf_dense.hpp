#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_ROHF_DENSE_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_ROHF_DENSE_HPP

// The response equation of ROHF written out element by element with guard digits: RSP-EQ-012 to
// RSP-EQ-015 and RSP-EQ-017. A is never formed as a product with a vector, and nothing of the
// module is used.

#include "dense.hpp"

namespace mahoqc::response_gradient::test {

template <RealScalar G> Guarded<G> times(const Guarded<G>& a, const Guarded<G>& b) {
    Guarded<G> c(a.rows, b.columns);
    for (Index q = 0; q < c.columns; ++q)
        for (Index r = 0; r < b.rows; ++r) {
            if (b(r, q).high == G(0) && b(r, q).low == G(0))
                continue;
            for (Index p = 0; p < c.rows; ++p)
                c(p, q) += a(p, r) * b(r, q);
        }
    return c;
}
template <RealScalar G> Guarded<G> transposed(const Guarded<G>& a) {
    Guarded<G> t(a.columns, a.rows);
    for (Index q = 0; q < a.columns; ++q)
        for (Index p = 0; p < a.rows; ++p)
            t(q, p) = a(p, q);
    return t;
}

// The numbers of a run, of type R, taken as exact. G holds the guarded pairs; it is R or wider.
template <RealScalar G> struct CommonDense {
    using T = Twofold<G>;
    using Square = std::array<Guarded<G>, 2>; // a matrix for each spin
    struct Pair {
        Index r, p;
        std::array<bool, 2> spins;
    };
    Index k, n;
    std::array<Index, 2> occupied;
    std::vector<Pair> pairs;
    Square fixed;                 // D' over the orbitals of each spin
    Square fock, projected;       // over the common orbitals
    std::vector<T> conditions, y; // g
    Guarded<G> electrons;         // the first line of RSP-EQ-017
    Guarded<G> matrix;            // A with the projected matrices of this test

    template <RealScalar R>
    CommonDense(const ResponseOrbitals<R>& x, const CorrelationDensities<R>& densities,
                const scf::ScfProblem<R>& problem)
        : k(problem.overlap.rows()), n(x.common.coefficients.columns()),
          occupied{x.spins[0].occupied, x.spins[1].occupied} {
        const Index c = occupied[1], o = occupied[0];
        const auto kind = [&](Index p0, Index p1, Index r0, Index r1, bool alpha, bool beta) {
            for (Index p = p0; p < p1; ++p)
                for (Index r = r0; r < r1; ++r)
                    pairs.push_back({r, p, {alpha, beta}});
        };
        kind(0, c, o, n, true, true);
        kind(c, o, o, n, true, false);
        kind(0, c, c, o, false, true);
        for (const R& value : problem.eri)
            eri_.emplace_back(convert<G>(value));
        common_ = guarded<G>(x.common.coefficients);
        const Guarded<G> turned = transposed(common_);
        for (std::size_t s = 0; s < 2; ++s)
            fock[s] = times(times(turned, guarded<G>(x.spins[s].fock_ao)), common_);
        project();
        build_electrons();
        matrix = electrons;
        for (Index b = 0; b < size(); ++b)
            for (Index a = 0; a < size(); ++a)
                matrix(a, b) += commutator(projected, at(a), at(b));
        right_hand_side(x, densities);
    }

    Index size() const { return std::ssize(pairs); }
    const Pair& at(Index i) const { return pairs[index(i)]; }
    static std::size_t index(Index i) { return static_cast<std::size_t>(i); }

    // The second line of RSP-EQ-017 for any symmetric matrices f.
    static T commutator(const Square& f, const Pair& row, const Pair& column) {
        const auto [r, p, unused] = row;
        const auto [s, q, spins] = column;
        T sum(0);
        for (std::size_t t = 0; t < 2; ++t) {
            if (!spins[t])
                continue;
            if (p == q)
                sum += f[t](r, s);
            if (r == s)
                sum -= f[t](p, q);
            if (p == s)
                sum += f[t](r, q);
            if (r == q)
                sum -= f[t](p, s);
        }
        return sum;
    }
    // A v with the projected matrices that are given: those of the run, for its residual.
    std::vector<T> product(const std::vector<T>& v, const Square& given) const {
        std::vector<T> out(index(size()));
        for (Index c = 0; c < size(); ++c)
            for (Index r = 0; r < size(); ++r)
                out[index(r)] += (electrons(r, c) + commutator(given, at(r), at(c))) * v[index(c)];
        return out;
    }
    // The largest element of y - A z for a given right-hand side. y, f^ and z are exact.
    template <RealScalar R>
    T residual(const linalg::Vector<R>& right, const std::vector<T>& z, const Square& given) const {
        T worst(0);
        const std::vector<T> image = product(z, given);
        for (Index r = 0; r < size(); ++r) {
            const T off = magnitude(T(convert<G>(right(r))) - image[index(r)]);
            if (worst < off)
                worst = off;
        }
        return worst;
    }

  private:
    void project() {
        projected = fock;
        for (const auto& [r, p, spins] : pairs) {
            const bool both = spins[0] && spins[1];
            T g(0);
            for (std::size_t s = 0; s < 2; ++s)
                if (spins[s])
                    g += fock[s](r, p);
            conditions.push_back(g);
            for (std::size_t s = 0; s < 2; ++s)
                if (spins[s]) // what the condition says is taken off, in equal parts
                    projected[s](r, p) = projected[s](p, r) = fock[s](r, p) - (both ? g / T(2) : g);
        }
    }
    const T& eri(Index a, Index b, Index c, Index d) const {
        return eri_[index(a + k * (b + k * (c + k * d)))];
    }
    // 2 (rp|sq) and (rs|pq) + (rq|ps) with p, q occupied in a spin. Two kinds of half-transformed
    // integrals are enough: (mu p|nu q) and (mu nu|p q).
    void build_electrons() {
        const Index m = occupied[0];
        electrons = Guarded<G>(size(), size());
        // one: (mu nu|la p), then the two kinds.
        std::vector<T> one(index(k * k * k * m)), direct(index(k * k * m * m)), other = direct;
        for (Index p = 0; p < m; ++p)
            for (Index ka = 0; ka < k; ++ka)
                for (Index x = 0; x < k * k * k; ++x)
                    one[index(x + k * k * k * p)] +=
                        eri_[index(x + k * k * k * ka)] * common_(ka, p);
        for (Index q = 0; q < m; ++q)
            for (Index p = 0; p < m; ++p)
                for (Index x = 0; x < k; ++x)
                    for (Index nu = 0; nu < k; ++nu)
                        for (Index mu = 0; mu < k; ++mu) {
                            const Index to = mu + k * (nu + k * (p + m * q));
                            direct[index(to)] += // (mu x|nu q) C_xp
                                one[index(mu + k * (x + k * (nu + k * q)))] * common_(x, p);
                            other[index(to)] += // (mu nu|x q) C_xp
                                one[index(mu + k * (nu + k * (x + k * q)))] * common_(x, p);
                        }
        const auto over = [&](const std::vector<T>& from) {
            std::vector<T> half(index(n * k * m * m)), all(index(n * n * m * m));
            for (Index x = 0; x < k * m * m; ++x)
                for (Index mu = 0; mu < k; ++mu)
                    for (Index r = 0; r < n; ++r)
                        half[index(r + n * x)] += from[index(mu + k * x)] * common_(mu, r);
            for (Index x = 0; x < m * m; ++x)
                for (Index s = 0; s < n; ++s)
                    for (Index nu = 0; nu < k; ++nu)
                        for (Index r = 0; r < n; ++r)
                            all[index(r + n * (s + n * x))] +=
                                half[index(r + n * (nu + k * x))] * common_(nu, s);
            return all;
        };
        const std::vector<T> rpsq = over(direct), rspq = over(other);
        const auto of = [&](const std::vector<T>& from, Index r, Index s, Index p,
                            Index q) -> const T& {
            return from[index(r + n * (s + n * (p + m * q)))];
        };
        for (Index b = 0; b < size(); ++b)
            for (Index a = 0; a < size(); ++a) {
                const auto& [r, p, rows] = at(a);
                const auto& [s, q, columns] = at(b);
                T sum(0);
                for (std::size_t x = 0; x < 2; ++x)
                    for (std::size_t t = 0; t < 2; ++t)
                        if (rows[x] && columns[t]) {
                            sum += T(2) * of(rpsq, r, s, p, q);
                            if (x == t) // (rq|ps) = (rq|sp): p and q change places
                                sum -= of(rspq, r, s, p, q) + of(rpsq, r, s, q, p);
                        }
                electrons(a, b) = sum;
            }
    }
    template <RealScalar R>
    void right_hand_side(const ResponseOrbitals<R>& x, const CorrelationDensities<R>& densities) {
        Square left; // y of a spin but for G, over the common orbitals
        std::array<Guarded<G>, 2> ao;
        for (std::size_t t = 0; t < 2; ++t) {
            const ResponseSpin<R>& spin = x.spins[t];
            const Guarded<G> c = guarded<G>(spin.coefficients), u = guarded<G>(spin.rotation),
                             f = guarded<G>(spin.fock),
                             theta = times(transposed(c), guarded<G>(densities.sets[t].theta));
            Guarded<G> d = guarded<G>(densities.sets[t].correction);
            const Guarded<G> given = d;
            for (const Index i : spin.active)
                for (const Index m : spin.frozen) {
                    T numerator = theta(m, i);
                    for (Index a = occupied[t]; a < n; ++a)
                        numerator += T(2) * f(m, a) * given(a, i);
                    d(m, i) = d(i, m) = numerator / (T(2) * (T(convert<G>(spin.energies(i))) -
                                                             T(convert<G>(spin.energies(m)))));
                }
            Guarded<G> own(n, n);
            const Guarded<G> fd = times(f, d), df = times(d, f);
            for (Index i = 0; i < occupied[t]; ++i)
                for (Index a = occupied[t]; a < n; ++a)
                    own(a, i) = (theta(i, a) - theta(a, i)) / T(2) - fd(a, i) + df(a, i);
            left[t] = times(times(u, own), transposed(u));
            ao[t] = times(times(c, d), transposed(c));
            fixed[t] = std::move(d);
        }
        // G of D' over the functions, then over the common orbitals.
        Square g{Guarded<G>(k, k), Guarded<G>(k, k)};
        for (Index ka = 0; ka < k; ++ka)
            for (Index la = 0; la < k; ++la)
                for (Index nu = 0; nu < k; ++nu)
                    for (Index mu = 0; mu < k; ++mu) {
                        const T direct = eri(mu, nu, la, ka) * (ao[0](la, ka) + ao[1](la, ka));
                        for (std::size_t t = 0; t < 2; ++t)
                            g[t](mu, nu) += direct - eri(mu, la, nu, ka) * ao[t](la, ka);
                    }
        const Guarded<G> turned = transposed(common_);
        for (std::size_t t = 0; t < 2; ++t)
            g[t] = times(times(turned, g[t]), common_);
        for (const auto& [r, p, spins] : pairs) {
            T sum(0);
            for (std::size_t t = 0; t < 2; ++t)
                if (spins[t])
                    sum += left[t](r, p) - g[t](r, p);
            y.push_back(sum);
        }
    }

    Guarded<G> common_;
    std::vector<T> eri_;
};

} // namespace mahoqc::response_gradient::test

#endif

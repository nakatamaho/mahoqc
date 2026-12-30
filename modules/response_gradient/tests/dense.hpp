#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_DENSE_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_DENSE_HPP

// The response equation written out over integrals of the orbitals, with guard digits, and its
// solution by elimination: RSP-EQ-003 to RSP-EQ-006 element by element, without a Fock build. With
// an element of D(0) between occupied and virtual orbitals RSP-EQ-028 to RSP-EQ-030 instead.

#include "twofold.hpp"

#include "mahoqc/response_gradient/response_gradient.hpp"

#include <array>
#include <concepts>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mahoqc::response_gradient::test {
using Real64 = std::type_identity_t<Binary64>;

template <RealScalar To, RealScalar From> To convert(const From& x) {
    if constexpr (std::same_as<To, From>)
        return x;
    else
        return math::convert<To>(x);
}

// A square or rectangular array of guarded numbers, columns together.
template <RealScalar G> struct Guarded {
    Index rows = 0, columns = 0;
    std::vector<Twofold<G>> values;
    Guarded() = default;
    Guarded(Index r, Index c) : rows(r), columns(c), values(static_cast<std::size_t>(r * c)) {}
    Twofold<G>& operator()(Index r, Index c) {
        return values[static_cast<std::size_t>(r + rows * c)];
    }
    const Twofold<G>& operator()(Index r, Index c) const {
        return values[static_cast<std::size_t>(r + rows * c)];
    }
};
template <RealScalar G, RealScalar R> Guarded<G> guarded(linalg::ConstMatrixView<R> m) {
    Guarded<G> out(m.rows(), m.columns());
    for (Index q = 0; q < out.columns; ++q)
        for (Index p = 0; p < out.rows; ++p)
            out(p, q) = Twofold<G>(convert<G>(m(p, q)));
    return out;
}

// Elimination with the largest pivot: A^-1.
template <RealScalar G> Guarded<G> inverted(Guarded<G> a) {
    using T = Twofold<G>;
    const Index size = a.rows;
    Guarded<G> b(size, size);
    for (Index i = 0; i < size; ++i)
        b(i, i) = T(1);
    for (Index step = 0; step < size; ++step) {
        Index pivot = step;
        for (Index r = step + 1; r < size; ++r)
            if (magnitude(a(pivot, step)) < magnitude(a(r, step)))
                pivot = r;
        if (!(T(0) < magnitude(a(pivot, step))))
            throw std::runtime_error("dense: a singular matrix");
        for (Index c = 0; c < size; ++c) {
            std::swap(a(step, c), a(pivot, c));
            std::swap(b(step, c), b(pivot, c));
        }
        const T scale = a(step, step);
        for (Index c = 0; c < size; ++c) {
            a(step, c) = a(step, c) / scale;
            b(step, c) = b(step, c) / scale;
        }
        for (Index r = 0; r < size; ++r) {
            if (r == step)
                continue;
            const T factor = a(r, step);
            for (Index c = 0; c < size; ++c) {
                a(r, c) -= factor * a(step, c);
                b(r, c) -= factor * b(step, c);
            }
        }
    }
    return b;
}

// The numbers of a run, of type R, taken as exact. G holds the guarded pairs; it is R or wider.
template <RealScalar G> struct Dense {
    using T = Twofold<G>;
    bool closed, mixed = false; // mixed: the general equations
    Index k, n, size = 0;
    struct Spin {
        Guarded<G> c, correction, theta, fock; // D(0); Theta and f over the orbitals
        std::vector<T> levels;
        Index occupied = 0, offset = 0;
    };
    std::vector<Spin> spins;
    std::array<std::vector<T>, 3> integrals; // (p q|r s) of the spins aa, bb, ab
    Guarded<G> matrix;                       // A
    std::vector<T> y;
    std::vector<Guarded<G>> fixed; // D'

    template <RealScalar R>
    Dense(const ResponseOrbitals<R>& x, const CorrelationDensities<R>& densities,
          const scf::ScfProblem<R>& problem)
        : closed(densities.spin_summed), k(problem.overlap.rows()),
          n(x.spins.front().coefficients.columns()) {
        for (std::size_t at = 0; at < x.spins.size(); ++at)
            for (Index i = 0; i < x.spins[at].occupied; ++i)
                for (Index a = x.spins[at].occupied; a < n; ++a)
                    mixed = mixed || densities.sets[at].correction(a, i) != R(0);
        for (std::size_t at = 0; at < x.spins.size(); ++at) {
            const ResponseSpin<R>& from = x.spins[at];
            Spin s;
            s.fock = guarded<G>(from.fock);
            s.c = guarded<G>(from.coefficients);
            s.occupied = from.occupied;
            s.offset = size;
            for (Index p = 0; p < n; ++p)
                s.levels.emplace_back(convert<G>(from.energies(p)));
            const Guarded<G> ao = guarded<G>(densities.sets[at].theta);
            s.theta = Guarded<G>(n, n);
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p)
                    for (Index m = 0; m < k; ++m)
                        s.theta(p, q) += s.c(m, p) * ao(m, q);
            Guarded<G> d = guarded<G>(densities.sets[at].correction);
            for (const Index i : from.active)
                for (const Index m : from.frozen) {
                    T numerator = s.theta(m, i);
                    for (Index a = s.occupied; mixed && a < n; ++a)
                        numerator += T(2) * s.fock(a, m) * d(a, i);
                    d(m, i) = d(i, m) =
                        numerator / (T(2) * (s.levels[index(i)] - s.levels[index(m)]));
                }
            fixed.push_back(std::move(d));
            size += s.occupied * (n - s.occupied);
            spins.push_back(std::move(s));
        }
        for (std::size_t pair = 0; pair < (closed ? 1U : 3U); ++pair)
            integrals[pair] =
                transformed<R>(problem.eri, spins[pair == 1 ? 1 : 0].c, spins[pair == 0 ? 0 : 1].c);
        build();
    }

    static std::size_t index(Index i) { return static_cast<std::size_t>(i); }
    const T& integral(std::size_t s, std::size_t t, Index p, Index q, Index r, Index u) const {
        if (s == 1 && t == 0)
            return integral(0, 1, r, u, p, q);
        return integrals[s == t ? s : 2][index(p + n * (q + n * (r + n * u)))];
    }

    // The largest element of y - A z for a given right-hand side. y and z are exact.
    template <RealScalar R>
    T residual(const linalg::Vector<R>& given, const std::vector<T>& z) const {
        T worst(0);
        const std::vector<T> image = product(z);
        for (Index r = 0; r < size; ++r) {
            const T off = magnitude(T(convert<G>(given(r))) - image[index(r)]);
            if (worst < off)
                worst = off;
        }
        return worst;
    }
    std::vector<T> product(const std::vector<T>& v) const {
        std::vector<T> out(index(size));
        for (Index c = 0; c < size; ++c)
            for (Index r = 0; r < size; ++r)
                out[index(r)] += matrix(r, c) * v[index(c)];
        return out;
    }

    Guarded<G> inverse() const { return inverted(matrix); }

  private:
    template <RealScalar R>
    std::vector<T> transformed(std::span<const R> eri, const Guarded<G>& a, const Guarded<G>& b) {
        std::vector<T> from;
        for (const R& x : eri)
            from.emplace_back(convert<G>(x));
        // Each quarter takes the first index and puts the new one last.
        for (const Guarded<G>* c : {&a, &a, &b, &b}) {
            const Index rest = std::ssize(from) / k;
            std::vector<T> to(index(rest * n));
            for (Index q = 0; q < n; ++q)
                for (Index x = 0; x < rest; ++x)
                    for (Index m = 0; m < k; ++m)
                        to[index(x + rest * q)] += (*c)(m, q) * from[index(m + k * x)];
            from = std::move(to);
        }
        return from;
    }

    void build() {
        matrix = Guarded<G>(size, size);
        y.assign(index(size), T(0));
        const std::size_t sets = spins.size();
        for (std::size_t s = 0; s < sets; ++s)
            for (Index i = 0; i < spins[s].occupied; ++i)
                for (Index a = spins[s].occupied; a < n; ++a) {
                    const Index row = place(s, a, i);
                    for (std::size_t t = 0; t < sets; ++t)
                        for (Index j = 0; j < spins[t].occupied; ++j)
                            for (Index b = spins[t].occupied; b < n; ++b) {
                                T x = T(closed ? 4 : 2) * integral(s, t, a, i, b, j);
                                if (s == t)
                                    x -= integral(s, s, a, b, i, j) + integral(s, s, a, j, i, b);
                                if (s == t && a == b && i == j)
                                    x += spins[s].levels[index(a)] - spins[s].levels[index(i)];
                                matrix(row, place(t, b, j)) = x;
                            }
                    T g(0);
                    for (Index q = 0; q < n; ++q)
                        for (Index p = 0; p < n; ++p) {
                            for (std::size_t t = 0; t < sets; ++t)
                                g +=
                                    T(closed ? 2 : 1) * integral(s, t, a, i, p, q) * fixed[t](p, q);
                            g -= integral(s, s, a, p, i, q) * fixed[s](p, q);
                        }
                    for (Index r = 0; mixed && r < n; ++r)
                        g += spins[s].fock(a, r) * fixed[s](r, i) -
                             fixed[s](a, r) * spins[s].fock(r, i);
                    y[index(row)] = (spins[s].theta(i, a) - spins[s].theta(a, i)) / T(2) - g;
                }
    }
    Index place(std::size_t s, Index a, Index i) const {
        return spins[s].offset + a - spins[s].occupied + (n - spins[s].occupied) * i;
    }
};

} // namespace mahoqc::response_gradient::test

#endif

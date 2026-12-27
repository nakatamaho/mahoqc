#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_HANDMADE_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_HANDMADE_HPP

// Small inputs made by hand for the tests of the contract, and the refusal of an input.

#include "model.hpp"

#include "mahoqc/core/error.hpp"

namespace mahoqc::response_gradient::test {

template <class F> void reject(F&& f, const std::string& text, ErrorKind kind) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location().empty() &&
                  std::string(e.what()).find(text) != std::string::npos,
              "wanted: " + text + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + text);
}

// A closed shell over orthonormal functions that are the orbitals, or c times them, with
// integrals, densities and matrices of zeros that a test fills. Functions beyond n are dropped.
template <RealScalar R> Input<R> hand(Index k, Index n, Index occupied, Index frozen, const R& c) {
    Input<R> x;
    x.k = k;
    x.n = n;
    x.n_alpha = x.n_beta = occupied;
    x.overlap = Matrix<R>(k, k);
    x.one_electron = Matrix<R>(k, k);
    x.zero = Matrix<R>(k, k);
    x.eri.resize(at(k * k * k * k));
    x.reduction.spectrum = Vector<R>(k);
    x.reduction.retained = Matrix<R>(k, n);
    x.reduction.dropped = Matrix<R>(k, k - n);
    SpinData<R> s;
    s.c = Matrix<R>(k, n);
    s.fock = Matrix<R>(n, n);
    s.density = Matrix<R>(k, k);
    s.fock_ao = Matrix<R>(k, k);
    s.correction = Matrix<R>(n, n);
    s.theta = Matrix<R>(k, n);
    s.levels = Vector<R>(n);
    s.occupied = occupied;
    for (Index p = 0; p < k; ++p) {
        x.overlap(p, p) = R(1) / (c * c);
        x.reduction.spectrum(p) = R(p < k - n ? 0 : 1);
        if (p < n)
            s.c(p, p) = c;
        if (p < occupied) {
            s.density(p, p) = c * c;
            (p < frozen ? s.frozen : s.active).push_back(p);
        }
    }
    for (Index p = 0; p < n; ++p)
        s.levels(p) = s.fock(p, p) = R(static_cast<int>(p)); // gaps of one
    x.gap = R(1) / R(64);
    x.spins.push_back(std::move(s));
    return x;
}
template <RealScalar R> void repulsion(Input<R>& x, std::array<Index, 4> i, const R& value) {
    for (int turn = 0; turn < 8; ++turn) {
        const std::size_t first = turn & 1 ? 1 : 0, second = turn & 2 ? 3 : 2;
        std::array<Index, 4> j{i[first], i[1 - first], i[second], i[5 - second]};
        if (turn & 4)
            j = {j[2], j[3], j[0], j[1]};
        x.eri[at(j[0] + x.k * (j[1] + x.k * (j[2] + x.k * j[3])))] = value;
    }
}
// One occupied orbital 0 and `virtuals` others that do not couple with each other. The element
// of A for orbital a is `matrix[a-1]`, by (00|aa) = a - matrix with a the gap; y is one.
template <RealScalar R> Input<R> diagonal(const std::vector<R>& matrix) {
    const Index n = std::ssize(matrix) + 1;
    Input<R> x = hand<R>(n, n, 1, 0, R(1));
    for (Index a = 1; a < n; ++a) {
        repulsion<R>(x, {0, 0, a, a}, R(R(static_cast<int>(a)) - matrix[at(a - 1)]));
        x.spins[0].theta(0, a) = R(2);
    }
    return x;
}

// An ROHF determinant whose functions, common orbitals and orbitals of both spins are the same,
// with U = 1, the given levels and everything else zero; a test fills in what it needs. The Fock
// matrices over functions and over orbitals are apart: a test that wants one determinant changes
// both, as `fock` does. The last `dropped` functions are in no orbital.
template <RealScalar R>
Input<R> open_hand(Index closed, Index open, Index virtuals,
                   const std::array<std::vector<R>, 2>& levels, Index dropped = 0) {
    const Index n = closed + open + virtuals, k = n + dropped;
    Input<R> x = hand<R>(k, n, closed + open, 0, R(1));
    x.spins.push_back(std::move(hand<R>(k, n, closed, 0, R(1)).spins[0]));
    x.method = scf::Method::rohf;
    x.spin_summed = false;
    x.n_beta = closed;
    x.common = {Matrix<R>(k, n), {}, closed, open, virtuals};
    for (std::size_t s = 0; s < 2; ++s) {
        x.spins[s].rotation = Matrix<R>(n, n);
        for (Index p = 0; p < n; ++p) {
            x.common.c(p, p) = x.spins[s].rotation(p, p) = R(1);
            x.spins[s].levels(p) = x.spins[s].fock(p, p) = x.spins[s].fock_ao(p, p) =
                levels[s][at(p)];
        }
    }
    return x;
}
// An element of the Fock matrix of one spin, between two orbitals that are functions.
template <RealScalar R> void fock(Input<R>& x, std::size_t spin, Index p, Index q, const R& value) {
    auto& s = x.spins[spin];
    s.fock(p, q) = s.fock(q, p) = s.fock_ao(p, q) = s.fock_ao(q, p) = value;
}
// The first `count` occupied orbitals of a spin are frozen.
template <RealScalar R> void freeze(Input<R>& x, std::size_t spin, Index count) {
    auto& s = x.spins[spin];
    s.frozen.clear();
    s.active.clear();
    for (Index p = 0; p < s.occupied; ++p)
        (p < count ? s.frozen : s.active).push_back(p);
}

} // namespace mahoqc::response_gradient::test

#endif

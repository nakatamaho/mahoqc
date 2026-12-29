#ifndef MAHOQC_POSTHF_TESTS_PAIR_DENSITY_MODEL_HPP
#define MAHOQC_POSTHF_TESTS_PAIR_DENSITY_MODEL_HPP

// References and amplitudes made by hand for the tests of the pair density, and its plan written
// out: docs/design/mp2-gradients.md, "Memory of the contraction phase".

#include "densities.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace mahoqc::posthf::test {
using posthf::detail::SpinCounts;

// Holes, active holes and particles of each spin; one spin is a closed shell.
struct Shape {
    std::string name;
    Index functions;
    std::vector<SpinCounts> spins;
    std::vector<Index> shells;
};
inline const std::vector<Shape>& shapes() {
    static const std::vector<Shape> all{
        {"closed shell", 9, {{3, 2, 5}}, {1, 3, 1, 3, 1}},
        {"closed shell, one pair", 5, {{1, 1, 1}}, {1, 1, 3}},
        {"closed shell, frozen", 6, {{2, 0, 4}}, {1, 5}},
        // The buffer is largest for a pair with a small first and a large second shell.
        {"closed shell, a large shell first", 9, {{2, 1, 7}}, {3, 1, 1, 1, 1, 1, 1}},
        {"two spins", 9, {{4, 3, 4}, {3, 2, 5}}, {3, 1, 5}},
        {"two spins, other widths", 8, {{4, 4, 3}, {1, 1, 6}}, {1, 5, 2}},
        // Pairs of beta alone give no doubles of equal spin, those of opposite spins remain.
        {"one hole of each spin", 6, {{1, 1, 5}, {1, 1, 5}}, {1, 3, 1, 1}},
        {"beta frozen", 8, {{4, 3, 4}, {2, 0, 6}}, {1, 3, 1, 3}},
        // The particles of beta would make the largest array, but beta has no double.
        {"beta frozen, small shells", 8, {{4, 3, 4}, {2, 0, 6}}, {1, 1, 1, 1, 1, 1, 1, 1}},
        {"no electron of beta", 7, {{2, 2, 5}, {0, 0, 7}}, {1, 1, 5}},
        {"alpha without particles", 6, {{5, 5, 0}, {3, 2, 2}}, {3, 3}},
        // The array with one transformed index is the largest one, over the holes.
        {"more holes than particles", 8, {{6, 6, 2}, {5, 5, 3}}, {1, 1, 1, 1, 1, 1, 1, 1}},
        {"singles alone", 6, {{2, 1, 4}, {1, 0, 5}}, {1, 3, 1, 1}},
        {"one hole of alpha alone, padded", 7, {{3, 1, 4}, {2, 0, 5}}, {3, 3, 1}},
        {"all frozen", 7, {{3, 0, 4}, {2, 0, 5}}, {3, 3, 1}},
    };
    return all;
}

inline std::vector<ShellRange> ranges(const std::vector<Index>& sizes) {
    std::vector<ShellRange> out;
    Index next = 0;
    for (const Index s : sizes) {
        out.push_back({next, s});
        next += s;
    }
    return out;
}

// The formula of the design written out for every pair of shells and of spins, in elements.
struct Elements {
    Index kept = 0, arrays = 0;
    bool doubles = false;
};
inline Elements by_hand(const Shape& shape, KeptAmplitudes over) {
    Elements out;
    const auto count = [&](std::size_t s, KeptAmplitudes of) -> Index {
        return (of == KeptAmplitudes::occupied ? shape.spins[s].occupied : shape.spins[s].active) *
               shape.spins[s].virtuals;
    };
    const std::size_t sets = shape.spins.size();
    for (std::size_t s = 0; s < sets; ++s)
        for (std::size_t t = s; t < sets; ++t)
            out.kept += count(s, over) * count(t, over);
    const auto exist = [&](std::size_t s, std::size_t t) {
        // A list of all doubles, i, a of s and j, b of t.
        for (Index i = 0; i < shape.spins[s].active; ++i)
            for (Index a = 0; a < shape.spins[s].virtuals; ++a)
                for (Index j = 0; j < shape.spins[t].active; ++j)
                    for (Index b = 0; b < shape.spins[t].virtuals; ++b)
                        if (sets == 1 || s != t || (i != j && a != b))
                            return true;
        return false;
    };
    Index before = 0;
    for (std::size_t m = 0; m < shape.shells.size(); ++m) {
        const Index size = shape.shells[m], upto = before + size;
        before = upto;
        Index sum = 0, second = 0;
        for (std::size_t t = 0; t < sets; ++t) {
            sum += size * upto * count(t, KeptAmplitudes::active);
            for (std::size_t s = 0; s < sets; ++s)
                if (exist(s, t)) {
                    out.doubles = true;
                    for (const Index left : {shape.spins[s].active, shape.spins[s].virtuals})
                        second = std::max(second, size * left * count(t, KeptAmplitudes::active));
                }
        }
        for (std::size_t n = 0; n <= m; ++n)
            second = std::max(second, size * shape.shells[n] * upto * upto);
        out.arrays = std::max(out.arrays, sum + second);
    }
    if (!out.doubles)
        out.arrays = 0;
    return out;
}

// Orbitals made of small numbers; frozen holes are the first and the last ones in turn.
template <RealScalar R> SpinReference<R> reference(const Shape& shape) {
    SpinReference<R> ref;
    ref.spin_summed = shape.spins.size() == 1;
    ref.method = ref.spin_summed ? scf::Method::rhf : scf::Method::uhf;
    Index seed = 4; // 3 is a fixed point: every coefficient would be the same number
    const auto next = [&]() -> R {
        seed = (seed * 73 + 41) % 257;
        return R(static_cast<int>(seed) - 128) / R(64);
    };
    for (const SpinCounts& c : shape.spins) {
        SpinOrbitals<R> s;
        const Index n = c.occupied + c.virtuals;
        s.coefficients = linalg::Matrix<R>(shape.functions, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < shape.functions; ++p)
                s.coefficients(p, q) = next();
        s.energies = linalg::Vector<R>(n);
        s.fock = linalg::Matrix<R>(n, n);
        s.occupied = c.occupied;
        const Index frozen = c.occupied - c.active;
        for (Index i = 0; i < c.occupied; ++i)
            (i < (frozen + 1) / 2 || i >= c.occupied - frozen / 2 ? s.frozen : s.active)
                .push_back(i);
        ref.spins.push_back(std::move(s));
    }
    return ref;
}

// Amplitudes with the symmetry of equal spins, in both forms.
template <RealScalar R>
Mp2Densities<R> amplitudes(const SpinReference<R>& ref, KeptAmplitudes over) {
    Mp2Densities<R> out;
    out.spin_summed = ref.spin_summed;
    out.kept = over;
    const auto add = [&](const SpinOrbitals<R>& s, const SpinOrbitals<R>& t, bool equal) -> void {
        const Index n = s.coefficients.columns();
        const auto holes = [&](const SpinOrbitals<R>& x) -> Index {
            return over == KeptAmplitudes::occupied ? x.occupied : std::ssize(x.active);
        };
        AmplitudeBlock<R> b;
        b.extents = {holes(s), n - s.occupied, holes(t), n - t.occupied};
        b.values = linalg::Vector<R>(b.extents[0] * b.extents[1] * b.extents[2] * b.extents[3]);
        for (std::size_t j = 0; j < t.active.size(); ++j)
            for (std::size_t i = 0; i < s.active.size(); ++i)
                for (Index c = 0; c < b.extents[3]; ++c)
                    for (Index a = 0; a < b.extents[1]; ++a) {
                        const auto number = [](Index x, Index y, Index z, Index w) -> Index {
                            return (x * 37 + y * 11 + z * 23 + w * 5 + x * w * 7) % 31 - 15;
                        };
                        const Index p = static_cast<Index>(i), q = static_cast<Index>(j);
                        Index x = number(p, a, q, c) + number(q, c, p, a);
                        if (equal && !ref.spin_summed)
                            x -= number(p, c, q, a) + number(q, a, p, c);
                        const Index row = over == KeptAmplitudes::occupied ? s.active[i] : p,
                                    column = over == KeptAmplitudes::occupied ? t.active[j] : q;
                        b.values(row +
                                 b.extents[0] * (a + b.extents[1] * (column + b.extents[2] * c))) =
                            R(static_cast<int>(x)) / R(32);
                    }
        out.amplitudes.push_back(std::move(b));
    };
    for (const auto& s : ref.spins)
        add(s, s, true);
    if (!ref.spin_summed)
        add(ref.spins[0], ref.spins[1], false);
    return out;
}

} // namespace mahoqc::posthf::test

#endif

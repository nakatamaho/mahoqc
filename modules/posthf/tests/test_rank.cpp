// The neutral rank decision of mahoqc/posthf/rank.hpp, MP2-EQ-008. The
// expected ranks are multiplicities of the trivial representation, worked out
// from the products of the irreducible representations.
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/posthf/rank.hpp"

#include <algorithm>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using enum RankStatus;
namespace sym = symmetry;

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

template <RealScalar R> struct Group {
    sym::Adaptation<R> adapted;
    sym::SpeciesSet<R> catalogue;
    explicit Group(std::vector<Index> sizes) { adapted.class_sizes = std::move(sizes); }
    // Real parts of the characters; a pair has its conjugate member too.
    void add(Index dimension, const std::vector<R>& characters, bool paired = false) {
        sym::Member<R> member;
        member.degree = paired ? 1 : dimension;
        for (const R& x : characters)
            member.characters.push_back({x});
        adapted.blocks.push_back(
            {"", dimension, 1, 0, paired, sym::FiniteSpecies{adapted.blocks.size()}});
        catalogue.species.push_back({"", dimension, {member}});
        if (paired)
            catalogue.species.back().members.push_back(member);
    }
    InvariantRanks<R> ranks() const { return {&adapted, &catalogue}; }
};

template <RealScalar R> void expect(InvariantRanks<R>& ranks, Quartet key, Index rank) {
    std::sort(key.begin(), key.end());
    do {
        const auto d = ranks(key);
        check(d.status == resolved && d.rank == rank, "rank");
    } while (std::next_permutation(key.begin(), key.end()));
}

template <RealScalar R> void finite() {
    // C2v: the four species multiply as two independent signs, so the product
    // is totally symmetric exactly when the exclusive or of the indices is zero.
    Group<R> c2v({1, 1, 1, 1});
    for (int s = 0; s < 4; ++s)
        c2v.add(1, {R(1), R(s & 2 ? -1 : 1), R(s & 1 ? -1 : 1), R((s == 1 || s == 2) ? -1 : 1)});
    auto abelian = c2v.ranks();
    check(abelian.character_factor() == R(0) && abelian.size() == 0, "unused");
    for (std::size_t a = 0; a < 4; ++a)
        for (std::size_t b = a; b < 4; ++b)
            for (std::size_t c = b; c < 4; ++c)
                for (std::size_t d = c; d < 4; ++d)
                    expect<R>(abelian, {a, b, c, d}, (a ^ b ^ c ^ d) == 0 ? 1 : 0);
    check(abelian.size() == 35, "one entry per multiset");
    const R e = scalar_traits<R>::epsilon();
    check(abelian.character_factor() > R(128) * e && abelian.character_factor() < R(129) * e,
          "allowance of order four");

    // C3v: A1, A2, E with E x E = A1 + A2 + E.
    Group<R> c3v({1, 2, 3});
    c3v.add(1, {R(1), R(1), R(1)});
    c3v.add(1, {R(1), R(1), R(-1)});
    c3v.add(2, {R(2), R(-1), R(0)});
    auto dihedral = c3v.ranks();
    expect<R>(dihedral, {2, 2, 2, 2}, 3);
    expect<R>(dihedral, {2, 2, 2, 0}, 1);
    expect<R>(dihedral, {2, 2, 2, 1}, 1);
    expect<R>(dihedral, {2, 2, 1, 1}, 1);
    expect<R>(dihedral, {2, 2, 0, 1}, 1); // (4 + 2 + 0) / 6
    expect<R>(dihedral, {2, 0, 0, 1}, 0);

    // C3 with the conjugate pair w + w*: the two partner copies count both.
    // (w + w*)^4 has 6 terms of zero phase, (w + w*)^3 has 2, (w + w*)^2 has 2.
    Group<R> c3({1, 1, 1});
    c3.add(1, {R(1), R(1), R(1)});
    c3.add(2, {R(1), R(-1) / R(2), R(-1) / R(2)}, true);
    auto cyclic = c3.ranks();
    expect<R>(cyclic, {1, 1, 1, 1}, 6);
    expect<R>(cyclic, {1, 1, 1, 0}, 2);
    expect<R>(cyclic, {1, 1, 0, 0}, 2);
    expect<R>(cyclic, {1, 0, 0, 0}, 0);
    expect<R>(cyclic, {0, 0, 0, 0}, 1);
}

template <RealScalar R> void continuous() {
    sym::SpeciesSet<R> rule;
    sym::Adaptation<R> atom;
    for (int l = 0; l < 3; ++l)
        atom.blocks.push_back({"", 2 * l + 1, 1, 0, false, sym::AtomicSpecies{l, l % 2 ? -1 : 1}});
    InvariantRanks<R> sphere(&atom, &rule);
    expect<R>(sphere, {1, 1, 1, 1}, 3); // common L of p x p and p x p: 0, 1, 2
    expect<R>(sphere, {1, 1, 2, 2}, 3);
    expect<R>(sphere, {2, 2, 2, 2}, 5);
    expect<R>(sphere, {2, 2, 2, 0}, 1);
    expect<R>(sphere, {1, 1, 1, 2}, 0); // odd parity
    check(sphere.character_factor() == R(0), "integer rule");
    sym::Adaptation<R> line;
    line.blocks = {{"", 1, 1, 0, false, sym::AxialSpecies{0, {}, 1}},
                   {"", 1, 1, 0, false, sym::AxialSpecies{0, {}, -1}},
                   {"", 2, 1, 0, false, sym::AxialSpecies{1, {}, {}}}};
    InvariantRanks<R> axis(&line, &rule);
    expect<R>(axis, {2, 2, 2, 2}, 3);
    expect<R>(axis, {2, 2, 0, 1}, 1); // pi x pi contains sigma-minus once
    expect<R>(axis, {0, 0, 0, 1}, 0);
    expect<R>(axis, {2, 0, 0, 0}, 0);

    atom.blocks[1].descriptor = sym::AtomicSpecies{std::numeric_limits<Index>::max(), -1};
    InvariantRanks<R> huge(&atom, &rule);
    check(huge({0, 0, 0, 1}).status == product_range, "degree overflow");
}

template <RealScalar R> void statuses() {
    InvariantRanks<R> off(nullptr, nullptr);
    check(off.status() == resolved && off({7, 0, 3, 9}).status == resolved &&
              off({7, 0, 3, 9}).rank == 1 && off.size() == 0,
          "no symmetry");
    Group<R> one({1});
    one.add(1, {R(1)});
    for (const auto& half :
         {InvariantRanks<R>(&one.adapted, nullptr), InvariantRanks<R>(nullptr, &one.catalogue)}) {
        auto ranks = half;
        check(ranks.status() == inconsistent && ranks({0, 0, 0, 0}).status == inconsistent,
              "half of the arguments");
    }
    auto good = one.ranks();
    check(good({0, 0, 0, 1}).status == inconsistent && good.size() == 0, "species index");
    expect<R>(good, {0, 0, 0, 0}, 1);

    const auto single = [](Index size, const R& character) -> RankStatus {
        Group<R> g({size});
        g.add(1, {character});
        return g.ranks()({0, 0, 0, 0}).status;
    };
    check(single(0, R(1)) == inconsistent, "class size");
    check(single(1, R(3) / R(2)) == unresolved, "no integer");
    const R top = scalar_traits<R>::largest();
    check(single(1, math::adjacent(top, true)) == unresolved, "nonfinite character");
    Group<R> missing({1});
    missing.add(1, {R(1)});
    missing.catalogue.species.clear();
    check(missing.ranks().status() == inconsistent, "catalogue size");
    Group<R> large({std::numeric_limits<Index>::max(), 1});
    large.add(1, {R(1), R(1)});
    check(large.ranks().status() == sum_range, "group order overflow");
    // a_n reaches 1/4 near n e = 1/129, and the denominator vanishes at n e = 1.
    const auto bits = scalar_traits<R>::precision();
    if (bits < 60) {
        const Index full = Index(1) << (bits - 1);
        check(single(full / 64, R(1)) == vacuous_allowance, "vacuous allowance");
        check(single(full, R(1)) == unresolved_precision, "exhausted precision");
    }
}

template <RealScalar R> void run() {
    finite<R>();
    continuous<R>();
    statuses<R>();
}
} // namespace

int main(int argc, char**) {
    try {
        establish_numerical_context({.mpfr_precision_bits = argc > 1 ? 512 : 256});
        if (argc == 1) {
            run<Binary32>();
            run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>();
#endif
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "stream.hpp"

#include "../../linalg/tests/weak_orbital.hpp"

#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string_view>
#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf::detail;
using linalg::Matrix;
namespace sym = symmetry;
using IDs = std::vector<Index>;
using Tuple = std::array<Index, 4>;
using Labels = std::vector<scf::OrbitalLabel>;
constexpr Index unlimited = std::numeric_limits<Index>::max();

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}
template <class F>
void refuses(ErrorKind kind, F f, const char* reason = "", const char* location = "") {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location &&
                  std::string_view(e.what()).find(reason) != std::string_view::npos,
              e.what());
        return;
    }
    throw std::runtime_error(std::string("missing refusal: ") + reason);
}
// The whole text and no location, as the callers of MP2 received them before the
// rank decision had a neutral status.
template <class F> void says(ErrorKind kind, std::string_view text, F f) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.what() == text && e.location().empty(), e.what());
        return;
    }
    throw std::runtime_error("missing refusal: " + std::string(text));
}
template <RealScalar R> Matrix<R> eye(Index n) {
    Matrix<R> m(n, n);
    for (Index i = 0; i < n; ++i)
        m(i, i) = 1;
    return m;
}

template <RealScalar R> void ranks() {
    using B = Bounds<R>;
    const B mixed = B{-3, 2}.times({-2, 5});
    check(mixed.lo == math::adjacent(R(-15), false) && mixed.hi == math::adjacent(R(10), true),
          "signed bounds");
    check(B{R(3) / R(4), 1}.recover(1) == 1 && B{0, R(1) / R(8)}.recover(1) == 0,
          "closed endpoints");
    for (B bad : {B{R(1) / R(4), R(1) / R(2)}, B{2, 2}})
        refuses(ErrorKind::numerical_failure, [&] { bad.recover(1); });
    refuses(ErrorKind::numerical_failure, [] { B::upper(scalar_traits<R>::largest()); });
    sym::Adaptation<R> a;
    sym::SpeciesSet<R> catalogue;
    for (Index m : {0, 1, 2, 4})
        a.blocks.push_back({"", m ? 2 : 1, 1, 0, false,
                            sym::AxialSpecies{m, {}, m ? std::nullopt : std::optional(1)}});
    a.blocks.push_back({"", 1, 1, 0, false, sym::AxialSpecies{0, {}, -1}});
    Ranks<R> axial(&a, &catalogue);
    Quartet key{1, 1, 2, 3};
    do {
        check(axial(key) == 1 && axial.size() == 1, "permutations share one cache entry");
    } while (std::next_permutation(key.begin(), key.end()));
    check(axial({1, 1, 1, 3}) == 0 && axial.size() == 2, "distinct multiset");
    check(axial({1, 1, 1, 1}) == 3 && axial({1, 1, 1, 3}) == 0 && axial({1, 1, 2, 3}) == 1 &&
              axial({0, 0, 0, 4}) == 0 && axial({0, 0, 4, 4}) == 1,
          "axial fixed space");
    a.blocks = {{"", 1, 1, 0, false, sym::AtomicSpecies{0, 1}},
                {"", 3, 1, 1, false, sym::AtomicSpecies{1, -1}}};
    Ranks<R> atom(&a, &catalogue);
    check(atom({1, 1, 1, 1}) == 3 && atom({1, 1, 1, 0}) == 0, "atomic fixed space");
    // C1: four copies of a perturbed unit trace. Only the empirical
    // expansion (about 128 eps per factor) can enclose one at +64 eps.
    const R eps = scalar_traits<R>::epsilon();
    a.class_sizes = {1};
    a.blocks = {{"", 1, 1, 0, false, sym::FiniteSpecies{0}}};
    sym::Member<R> unit;
    unit.degree = 1;
    unit.characters = {{1}};
    catalogue.species = {{"", 1, {unit}}};
    auto shifted = [&](const R& shift) {
        catalogue.species[0].members[0].characters[0].real = R(1) + shift * eps;
        return Ranks<R>(&a, &catalogue)({0, 0, 0, 0});
    };
    check(shifted(R(64)) == 1, "expanded C1 trace");
    refuses(ErrorKind::numerical_failure, [&] { shifted(R(512)); }, "invariant rank");
    says(ErrorKind::numerical_failure, "Unresolved MP2 invariant rank", [&] { shifted(R(512)); });
    says(ErrorKind::internal_error, "Inconsistent MP2 symmetry mapping",
         [&] { Ranks<R>(&a, nullptr); });
    says(ErrorKind::internal_error, "Inconsistent MP2 symmetry mapping",
         [&] { Ranks<R>(&a, &catalogue)({0, 0, 0, 1}); });
    {
        sym::Adaptation<R> large;
        const sym::SpeciesSet<R> none;
        large.blocks = {{"", 1, 1, 0, false, sym::AtomicSpecies{unlimited, -1}}};
        says(ErrorKind::unsupported, "MP2 tensor size out of range",
             [&] { Ranks<R>(&large, &none)({0, 0, 0, 0}); });
        large.class_sizes = {unlimited, 1};
        says(ErrorKind::unsupported, "MP2 payload sum out of range",
             [&] { Ranks<R>(&large, &none); });
    }
    // q eps = 1 leaves no precision, q eps = 1/64 an allowance above 1/4. In the
    // other types no Index is that large.
    if constexpr (std::is_same_v<R, Binary32> || std::is_same_v<R, Binary64>) {
        constexpr Index whole = std::is_same_v<R, Binary32> ? Index{1} << 23 : Index{1} << 52;
        check(math::from_integer<R>(whole) * eps == 1, "the inverse of the precision");
        says(ErrorKind::numerical_failure, "Unresolved MP2 precision", [] { allowance<R>(whole); });
        says(ErrorKind::numerical_failure, "Vacuous MP2 allowance",
             [] { allowance<R>(whole / 64); });
    }
    // Corrupt one-class catalogue: (1/eps,0,1,1) encloses roughly
    // [-128,128]. The first admissible integer is zero absent the width gate.
    a.blocks.clear();
    catalogue.species.clear();
    for (const R& trace : std::array<R, 4>{R(1) / eps, 0, 1, 1}) {
        a.blocks.push_back({"", 1, 1, 0, false, sym::FiniteSpecies{a.blocks.size()}});
        unit.characters[0].real = trace;
        catalogue.species.push_back({"", 1, {unit}});
    }
    Ranks<R> wide(&a, &catalogue);
    refuses(ErrorKind::numerical_failure, [&] { wide({0, 1, 2, 3}); }, "invariant rank");
    check(wide.character_factor() > R(128) * eps && wide.character_factor() < R(129) * eps,
          "finite nonvacuous radius");
    refuses(ErrorKind::numerical_failure, [] { B{0, 1}.recover(1); });
    catalogue.species.clear();
    // Vector representation of the proper icosahedral group, SYM derivation.
    a.blocks = {{"", 3, 1, 0, false, sym::FiniteSpecies{0}}};
    a.class_sizes = {1, 15, 20, 12, 12};
    const R root = math::sqrt(R(5));
    sym::Member<R> vector;
    vector.degree = 3;
    vector.characters = {{3}, {-1}, {0}, {(R(1) + root) / R(2)}, {(R(1) - root) / R(2)}};
    catalogue.species.push_back({"", 3, {vector}});
    Ranks<R> finite(&a, &catalogue);
    check(finite({0, 0, 0, 0}) == 3, "icosahedral rank");
    catalogue.species[0].members[0].characters[0].real = 2;
    refuses(ErrorKind::numerical_failure, [&] {
        Ranks<R> damaged(&a, &catalogue);
        damaged({0, 0, 0, 0});
    });
}

// Two inequivalent signs in a rotated X frame, with one positive dropped mode.
template <RealScalar R> void frames() {
    sym::Adaptation<R> a;
    auto s = eye<R>(5);
    s(4, 4) = R(1) / R(64);
    a.frame = Matrix<R>(5, 4);
    a.retained = eye<R>(4);
    a.coefficients = Matrix<R>(5, 4);
    for (Index i = 0; i < 4; ++i)
        a.coefficients(i, i) = 1;
    a.blocks = {{"", 1, 2, 0, false, sym::FiniteSpecies{0}},
                {"", 1, 2, 2, false, sym::FiniteSpecies{1}}};
    a.retained(0, 0) = a.retained(2, 2) = R(3) / R(5);
    a.retained(0, 2) = R(4) / R(5);
    a.retained(2, 0) = -a.retained(0, 2);
    auto action = eye<R>(4);
    for (Index i = 0; i < 4; ++i)
        for (Index j = 0; j < 4; ++j) {
            a.frame(i, j) = a.retained(j, i);
            action(i, j) = 0;
            for (Index r = 0; r < 4; ++r)
                action(i, j) += a.retained(i, r) * a.retained(j, r) * R(r < 2 ? 1 : -1);
        }
    a.checks.emplace_back(std::move(action), 1);
    Matrix<R> c(5, 4);
    c(0, 0) = c(2, 1) = c(3, 2) = c(1, 3) = 1;
    s(0, 0) = 4;
    for (Index j = 0; j < 4; ++j) {
        a.frame(0, j) /= R(2);
        a.coefficients(0, j) /= R(2);
        c(0, j) /= R(2);
    }
    Labels labels{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    auto gather = [&] { return slices<R>(s, c, 2, {}, &a, labels); };
    auto x = gather();
    check(x.holes.at(0) == IDs{0} && x.holes.at(1) == IDs{1} &&
              x.particles.at(0) == IDs{3} && x.particles.at(1) == IDs{2}, "interleaved gather");
    for (Index p = 0; p < 4; ++p)
        for (Index i = 0; i < 5; ++i)
            // Two four-term rotations of unit-bounded columns.
            check(math::abs(R(x.coefficients(i, p) - c(i, p))) <= R(8) * scalar_traits<R>::epsilon(),
                  "metric reconstruction");
    c(2, 0) = scalar_traits<R>::epsilon();
    check(gather().coefficients(2, 0) == 0, "off-species term not masked");
    c(2, 0) = 0;
    c(4, 0) = 1;
    refuses(ErrorKind::numerical_failure, gather);
    c(4, 0) = 0;
    labels[1].row = 1;
    refuses(ErrorKind::internal_error, gather);
    labels[1].row = 0;
    labels[1].copy = 1;
    refuses(ErrorKind::internal_error, gather);
    labels[1].copy = 0;
    c(2, 0) = 1;
    refuses(ErrorKind::numerical_failure, gather);
    c(2, 0) = 0;
    std::swap(c(0, 0), c(2, 0));
    std::swap(c(0, 1), c(2, 1));
    refuses(ErrorKind::numerical_failure, gather);
}

// Which limit opens which test: Adaptation::metric only the reconstruction,
// Adaptation::invariance only the commutators with the actions, none the off-species entries.
// To tell them apart, the first part sets the two limits on their own; no spectrum gives such
// pairs. The commutators and the weak orbital use the limits of one spectrum.
template <RealScalar R> void metric_limits() {
    const R e = scalar_traits<R>::epsilon();
    const R x = R(4096) * e; // 32 times the gate for four functions
    sym::Adaptation<R> a;
    Matrix<R> s, c;
    Labels labels;
    // An orthonormal frame of the last n functions with one copy per block; the first orbital is
    // occupied.
    const auto model = [&](Index k, Index n) {
        s = eye<R>(k);
        c = Matrix<R>(k, n);
        for (Index i = 0; i < n; ++i)
            c(k - n + i, i) = 1;
        a = {};
        a.frame = c.clone();
        a.retained = eye<R>(n);
        a.coefficients = c.clone();
        labels.clear();
        for (Index i = 0; i < n; ++i) {
            a.blocks.push_back({"", 1, 1, i, false, sym::FiniteSpecies{static_cast<std::size_t>(i)}});
            labels.push_back({static_cast<std::size_t>(i), 0, 0});
        }
    };
    const auto act = [&](Matrix<R> action) {
        a.checks.clear();
        a.checks.emplace_back(std::move(action), 1);
    };
    const auto gather = [&] { return slices<R>(s, c, 1, {}, &a, labels); };
    const auto with = [&](const R& metric, const R& invariance) {
        a.metric = metric;
        a.invariance = invariance;
    };
    const auto refused = [&](const char* reason) {
        refuses(ErrorKind::numerical_failure, gather, reason);
    };
    model(4, 4);
    act(eye<R>(4));
    (void)gather();
    // One retained vector contains x of another species: the projectors, which use the frame and
    // the actions, do not see it, and the entry keeps its gate.
    a.retained(2, 0) = x;
    refused("off-species leakage");
    with(R(R(4) * x), R(R(4) * x));
    refused("off-species leakage");
    // The adapted coefficients differ by x from frame and retained transform. The limit is
    // twice the metric limit for four orbitals.
    a.retained = eye<R>(4);
    a.coefficients(0, 0) = R(1) + x;
    with(R(0), R(R(4) * x));
    refused("slice reconstruction");
    with(R(x * R(15) / R(32)), R(0));
    refused("slice reconstruction");
    with(R(x * R(17) / R(32)), R(0));
    (void)gather();
    a.coefficients(0, 0) = 1;
    const R infinite = scalar_traits<R>::largest() * R(2);
    for (const R& bad : {R(-x), R(R(1) / R(4)), infinite, R(infinite - infinite)}) {
        with(bad, R(0));
        refuses(ErrorKind::internal_error, gather);
        with(R(0), bad);
        refuses(ErrorKind::internal_error, gather);
    }
    // K = 8, n = 3, condition 208, and an action with an element of `spacings` e between the
    // occupied orbital and another, which is the commutator. 208 e lies between a_6 and a_8.
    const auto commutator = [&](const R& metric, const R& invariance, int spacings) {
        model(8, 3);
        auto action = eye<R>(3);
        action(1, 1) = -1;
        action(1, 0) = R(spacings) * e;
        act(std::move(action));
        with(metric, invariance);
    };
    linalg::Vector<R> spectrum(8);
    for (Index i = 0; i < 5; ++i)
        spectrum(i) = R(1) / R(1073741824);
    spectrum(5) = R(1) / R(128);
    spectrum(6) = 1;
    spectrum(7) = R(13) / R(8);
    const R metric = linalg::metric_limit<R>(spectrum, 3).value();
    const R invariance = linalg::invariance_limit<R>(spectrum, 3).value();
    check(invariance == R(208) * e && metric > R(255) * e, "limits of the fixture");
    commutator(metric, invariance, 200);
    (void)gather();
    commutator(metric, invariance, 232);
    refused("occupied projector");
    commutator(metric, R(0), 200);
    refused("occupied projector");
    commutator(metric, R(0), 180);
    (void)gather();
    // The weak orbital: a written loop for S C misses the reconstruction limit, 2^(1/2) times
    // that of the metric.
    const test::WeakOrbital<R> weak;
    model(2, 2);
    auto action = eye<R>(2);
    action(0, 0) = -1;
    act(std::move(action));
    s = weak.overlap.clone();
    c = weak.vectors.clone();
    a.frame = c.clone();
    a.coefficients = c.clone();
    const R limit = linalg::metric_limit<R>(weak.spectrum, 2).value();
    with(limit, linalg::invariance_limit<R>(weak.spectrum, 2).value());
    (void)gather();
    check(test::written_defect<R>(s, c, 0) > R(3) / R(2) * limit * math::sqrt(R(2)),
          "the written product shows no loss: the test is empty");
}

template <RealScalar R> void frozen_copies() {
    sym::Adaptation<R> a;
    auto s = eye<R>(4);
    a.frame = eye<R>(4);
    a.retained = eye<R>(4);
    a.coefficients = eye<R>(4);
    a.blocks = {{"", 2, 2, 0, false, sym::FiniteSpecies{0}}};
    Matrix<R> action(4, 4), c(4, 4);
    Labels labels;
    for (Index copy = 0; copy < 2; ++copy) {
        action(copy, copy + 2) = -1;
        action(copy + 2, copy) = 1;
        for (Index row = 0; row < 2; ++row) {
            labels.push_back({0, copy, row});
            c(2 * row + copy, 2 * copy + row) = 1;
        }
    }
    a.checks.emplace_back(std::move(action), 1);
    auto freeze = [&](const IDs& ids) { return slices<R>(s, c, 4, ids, &a, labels); };
    check(freeze({0, 1}).holes.at(0) == IDs{2, 3}, "whole-copy active IDs");
    refuses(ErrorKind::invalid_input, [&] { freeze({0}); }, "splits", "mp2.frozen_core");
    // Exchange just row one. The full occupied projector is still identity.
    for (Index i = 0; i < 4; ++i)
        std::swap(c(i, 1), c(i, 3));
    const auto all = freeze({});
    for (Index p = 0; p < 4; ++p)
        for (Index i = 0; i < 4; ++i)
            check(all.coefficients(i, p) == c(i, p), "partner reconstruction");
    refuses(ErrorKind::numerical_failure, [&] { freeze({0, 1}); }, "frozen projector");
}

// Synthetic within-gate probes, not SCF solutions. Under nearest-even two half-minimum
// products can disappear despite a finite final dot: they count as zero.
template <RealScalar R> void coefficient_range() {
    const R t = math::integer_power(R(1) / R(2), Index(75));
    const R tiny = math::adjacent(R(0), true);
    check(t != 0 && t * t == 0 && (R(2) * t) * t == tiny && tiny > 0, "half-minimum trigger");
    auto s = eye<R>(4), c = eye<R>(4);
    sym::Adaptation<R> a;
    a.frame = eye<R>(4);
    a.retained = eye<R>(4);
    a.blocks = {{"", 1, 4, 0, false, sym::FiniteSpecies{0}}};
    a.checks.emplace_back(eye<R>(4), 1);
    Labels labels{{0, 0, 0}, {0, 1, 0}, {0, 2, 0}, {0, 3, 0}};
    auto gather = [&] { return slices<R>(s, c, 2, {}, &a, labels); };
    // The unit matrix with other elements: the exact result with every lost product zero.
    struct Entry {
        Index i, p;
        R value;
    };
    const auto gives = [&](std::vector<Entry> entries, const char* what) {
        auto expected = eye<R>(4);
        for (const Entry& e : entries)
            expected(e.i, e.p) = e.value;
        const auto found = gather();
        for (Index p = 0; p < 4; ++p)
            for (Index i = 0; i < 4; ++i)
                check(found.coefficients(i, p) == expected(i, p), what);
    };
    for (Index r : {1, 2}) {
        a.frame(0, r) = t;
        a.frame(r, 0) = -t;
    }
    a.coefficients = a.frame.clone();
    c = a.frame.clone();
    for (Index r : {1, 2}) {
        c(r, 3) = t;
        c(3, r) = -t;
    }
    c(0, 3) = tiny;
    // The first loss is in (X^T SC)(0,0), others in every column. C comes back as it was.
    gives({{1, 0, -t}, {2, 0, -t}, {0, 1, t}, {0, 2, t}, {3, 1, -t}, {3, 2, -t}, {0, 3, tiny},
           {1, 3, t}, {2, 3, t}},
          "lost products of X^T SC");
    // X^T C now preserves both tiny factors in column 3 without multiplying them.
    c = eye<R>(4);
    for (Index r : {1, 2}) {
        a.frame(r, 0) = a.coefficients(r, 0) = 0;
        c(r, 3) = t;
    }
    // L(r,0) is also t: products are lost in the columns 0 and 3.
    gives({{0, 1, t}, {0, 2, t}, {1, 0, t}, {2, 0, t}, {1, 3, t}, {2, 3, t}},
          "lost products of the fusion");
    // Cancel L(r,0) exactly: only the two half-minima in (0,3) are left.
    c(1, 0) = c(2, 0) = -t;
    gives({{0, 1, t}, {0, 2, t}, {1, 3, t}, {2, 3, t}}, "lost products of the fusion in (0,3)");
    c(1, 0) = c(2, 0) = 0;
    a.frame = eye<R>(4);
    a.coefficients = eye<R>(4);
    s(0, 1) = s(1, 0) = t;
    gives({{0, 1, t}, {1, 0, t}, {1, 3, t}, {2, 3, t}}, "lost product of SC in (0,3)");
    s = eye<R>(4);
    a.retained(1, 0) = a.coefficients(1, 0) = t;
    gives({{0, 1, t}, {1, 0, t}, {1, 3, t}, {2, 3, t}}, "lost product of U^T Y in (0,3)");
    a.retained = eye<R>(4);
    a.coefficients = eye<R>(4);
    c(0, 3) = tiny;
    check(gather().coefficients(0, 3) == tiny, "subnormal survives all dots");
    s(0, 1) = s(1, 0) = math::integer_power(R(1) / R(2), Index(20));
    c(0, 3) = -s(0, 1) * t;
    check(gather().coefficients(0, 3) == 0, "exact cancellation");
}

// Each of the four dots of the slices, in every type: a lost product counts as zero, a product
// or a sum that is not finite is refused with its place.
template <RealScalar R> void coefficient_dots() {
    const R o(0), one(1), t = scalar_traits<R>::smallest_normal();
    const R top = scalar_traits<R>::largest(), infinity = top * R(2);
    check(t > o && t * t == o && !math::is_finite(infinity), "planted values");
    for (int dot = 0; dot < 4; ++dot) {
        // The product `left` times C(1,0) = `right` is formed in this dot only, for element
        // (0,0) and the index 1. `first` times one is the product before it.
        const auto element = [&](const R& first, const R& left, const R& right) -> R {
            auto s = eye<R>(2), c = eye<R>(2);
            sym::Adaptation<R> a;
            a.frame = eye<R>(2);
            a.retained = eye<R>(2);
            a.coefficients = eye<R>(2);
            a.blocks = {{"", 1, 2, 0, false, sym::FiniteSpecies{0}}};
            a.checks.emplace_back(eye<R>(2), 1);
            c(1, 0) = right;
            Matrix<R>& m = dot == 0 ? s : dot == 1 ? a.frame : dot == 2 ? a.retained : a.coefficients;
            const bool row = dot == 0 || dot == 3; // the others enter transposed
            m(0, 0) = first;
            (row ? m(0, 1) : m(1, 0)) = left;
            return slices<R>(s, c, 1, {}, &a, Labels{{0, 0, 0}, {0, 1, 0}}).coefficients(0, 0);
        };
        check(element(one, t, t) == one && element(one, -t, t) == one, "a lost product");
        constexpr const char* stages[]{"SC", "X^T SC", "U^T Y", "fusion"};
        const std::string text = std::string("MP2 ") + stages[dot] +
                                 " range failure at row 0, MO column 0, contracted index 1";
        for (const auto& [first, left, right] :
             {std::array<R, 3>{one, top, R(2)},
              {top, top, one},
              {one, infinity, one},
              {one, infinity, o},
              {one, R(infinity - infinity), one}})
            says(ErrorKind::numerical_failure, text, [&] { element(first, left, right); });
    }
}

// MP2-EQ-002: a single dense, unlabelled path with the original C. The
// independent direct-AO tests of these quarters live in test_transform.
template <RealScalar R>
std::map<Tuple, R> dense(const std::vector<R>& eri, const Matrix<R>& x, const Matrix<R>& y,
                         Index nx, Index ny) {
    std::map<Tuple, R> values;
    IDs ix, ax, iy, ay;
    for (Index p = 0; p < x.columns(); ++p)
        (p < nx ? ix : ax).push_back(p);
    for (Index p = 0; p < y.columns(); ++p)
        (p < ny ? iy : ay).push_back(p);
    Payload payload{unlimited};
    Transform<R>(eri, x, y).rectangle(payload, {ix, ax, iy, ay},
                                      [&](const auto&, const auto&, const auto&, const auto& g) {
                                          std::size_t pos = 0;
                                          for (Index b : ay)
                                              for (Index j : iy)
                                                  for (Index a : ax)
                                                      for (Index i : ix)
                                                          values[{i, a, j, b}] = g.values[pos++];
                                      });
    return values;
}

using Edge = std::tuple<Task, Index, Index, Quartet>; // task, batch start, depth, species prefix
using Entry = std::pair<Task, Tuple>;
Quartet species(const Labels& x, const Labels& y, Tuple ids) {
    Quartet key{};
    for (std::size_t h = 0; h < 4; ++h)
        key[h] = (h < 2 ? x : y).data()[ids[h]].species;
    return key;
}

template <RealScalar R> struct Model {
    Matrix<R> c;
    Labels labels;
    Index occupied;
    SpinSlices<R> spin;
};

template <RealScalar R, class Allowed>
void compare(const std::vector<R>& eri, const Model<R>& alpha, const Model<R>* beta, Ranks<R>& rank,
             Allowed allowed, Index expected = -1) {
    const Index k = alpha.c.rows();
    // Unit-scale AO entries, near-orthogonal factors. Allow 32 rounding
    // units per term of four length-K dots and the two frame changes,
    // with K^2 bounding the product of four column one-norms.
    const R tol = math::from_integer<R>(32 * 6 * k * k * k) * scalar_traits<R>::epsilon();
    std::map<Entry, R> reference, unblocked;
    std::set<Entry> direct;
    std::set<Quartet> candidates, retained;
    std::map<Task, std::pair<const Model<R>*, const Model<R>*>> spins;
    spins[Task::aa] = {&alpha, &alpha};
    if (beta)
        spins[Task::bb] = {beta, beta};
    spins[Task::ab] = {&alpha, beta ? beta : &alpha};
    std::set<std::multiset<std::size_t>> keys;
    for (auto [task, pair] : spins) {
        const auto [x, y] = pair;
        const auto values = dense(eri, x->c, y->c, x->occupied, y->occupied);
        for (const auto& [ids, value] : values) {
            auto [i, a, j, b] = ids;
            const auto key = species(x->labels, y->labels, ids);
            unblocked[{task, ids}] = value;
            const bool keep = allowed(key);
            check((rank(key) > 0) == keep, "independent mask");
            if (beta) {
                keys.emplace(key.begin(), key.end());
                check(rank.size() == keys.size(), "shared AA/BB/AB rank cache");
            }
            if (!keep)
                check(math::abs(value) <= tol, "nonzero omitted entry");
            if (task != Task::ab && (i >= j || a == b))
                continue;
            candidates.insert(key);
            if (!keep)
                continue;
            retained.insert(key);
            reference[{task, ids}] = value;
            if (task == Task::ab || a < b)
                direct.emplace(task, ids);
        }
    }
    if (expected >= 0)
        check(std::ssize(retained) == expected, "survivor count");
    if (expected == 8)
        check(candidates.size() == 16 && direct.size() == 148, "Cinfv domains");
    Index bytes = sizeof(R);
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<R, MultiPrecision>)
        // The limbs and, in front of them, the word with their number, which
        // core-stored_bytes measures.
        bytes += static_cast<Index>(mpfr_custom_get_size(scalar_traits<R>::precision())) +
                 Index{sizeof(mp_size_t)};
#endif
    // Enumerate actual tuple prefixes for each possible width. Reconstruct
    // reservations from their extents, independent of the production plan.
    Index widest = 0;
    for (const auto& [task, ids] : direct) {
        const auto* x = spins.at(task).first;
        widest = std::max(widest, std::ssize(x->spin.holes.at(x->labels.data()[ids[0]].species)));
    }
    Index last_peak = 0;
    for (Index width = widest; width >= 1; --width) {
        std::map<Edge, Index> edges;
        for (const auto& [entry, value] : reference) {
            const auto& [task, ids] = entry;
            const auto [x, y] = spins.at(task);
            const auto key = species(x->labels, y->labels, ids);
            const auto& holes = x->spin.holes.at(key[0]);
            const Index start =
                ((std::find(holes.begin(), holes.end(), ids[0]) - holes.begin()) / width) * width;
            const Index u = std::min(width, std::ssize(holes) - start),
                        v = std::ssize(y->spin.holes.at(key[2]));
            const Index a = std::ssize(x->spin.particles.at(key[1])),
                        b = std::ssize(y->spin.particles.at(key[3]));
            const Index first = holes.data()[start];
            edges[{task, first, 1, {key[0]}}] = u * k * k * k;
            edges[{task, first, 2, {key[0], key[2]}}] = u * v * k * k;
            edges[{task, first, 3, {key[0], key[2], key[1]}}] = u * v * a * k;
            edges[{task, first, 4, {key[0], key[2], key[1], key[3]}}] = u * v * a * b;
        }
        Index peak = 0;
        for (const auto& [edge, size] : edges) {
            auto [task, id, depth, key] = edge;
            if (depth != 4)
                continue;
            Index live = size * (task != Task::ab && key[2] != key[3] ? 2 : 1);
            for (const auto& [prefix, slots] : edges) {
                auto [t, p, d, q] = prefix;
                if (t == task && p == id && d < 4 && (d == 1 || q[1] == key[1]))
                    live += slots;
            }
            peak = std::max(peak, live * bytes);
        }
        if (width == 1) {
            Payload small{peak - 1};
            StreamVisitor<R> fail;
            fail.edge = [](Task, const PairBlock<R>&) { check(false, "edge despite short payload"); };
            fail.leaves = [](const Leaves<R>&) { check(false, "leaf despite short payload"); };
            refuses(ErrorKind::invalid_input, [&] {
                stream<R>(eri, alpha.spin, beta ? &beta->spin : nullptr, rank, small, fail);
            }, "needs at least", "mp2.memory_mib");
            check(!small.peak, "late memory refusal");
        }
        if (peak == last_peak)
            continue;
        last_peak = peak;
        Payload payload{peak};
        auto pending = direct;
        bool later = false, allowed_zero = false, mixed = false;
        std::map<Edge, Index> seen;
        StreamVisitor<R> visit;
        visit.edge = [&](Task task, const PairBlock<R>& block) {
            const auto [x, y] = spins.at(task);
            Quartet prefix{};
            const std::array<std::size_t, 4> order{0, 2, 1, 3};
            for (Index h = 0; h < block.depth; ++h) {
                const auto slot = order.data()[h];
                prefix.data()[h] =
                    (slot < 2 ? x : y)->labels.data()[block.axes[slot].front()].species;
            }
            Edge edge{task, block.axes[0].front(), block.depth, prefix};
            check(seen.emplace(edge, block.size).second, "repeated prefix");
            if (block.depth == 4) {
                std::size_t pos = 0;
                for (Index b : block.axes[3])
                    for (Index j : block.axes[2])
                        for (Index a : block.axes[1])
                            for (Index i : block.axes[0]) {
                                const R& value = block.values[pos++];
                                allowed_zero |= math::abs(value) <= tol;
                                mixed |= math::abs(value) > tol && prefix[0] == prefix[2] &&
                                         x->labels.data()[i].row != x->labels.data()[a].row;
                                check(math::abs(R(value - unblocked.at({task, {i, a, j, b}}))) <=
                                          tol,
                                      "leaf value");
                            }
            }
        };
        visit.leaves = [&](const Leaves<R>& leaves) {
            const auto task = leaves.task;
            check(bool(leaves.second) == (task != Task::ab && leaves.key[1] != leaves.key[3]),
                  "paired leaf");
            if (leaves.second)
                check(leaves.key[1] < leaves.key[3], "leaf order");
            leaves.tuples(
                [&](Index i, Index a, Index j, Index b, const R& value, const R* swapped) {
                    const Entry key{task, {i, a, j, b}};
                    check(pending.erase(key) == 1, "direct domain");
                    if (task != Task::ab && leaves.second &&
                        leaves.second->axes[1].size() != leaves.second->axes[3].size() &&
                        leaves.second->axes[1].front() == a)
                        later = true;
                    check(math::abs(R(value - reference.at(key))) <= tol, "direct value");
                    check(bool(swapped) == (task != Task::ab), "exchange presence");
                    if (swapped)
                        check(math::abs(R(*swapped - reference.at({task, {i, b, j, a}}))) <= tol,
                              "exchange value");
                });
        };
        const auto result =
            stream<R>(eri, alpha.spin, beta ? &beta->spin : nullptr, rank, payload, visit);
        check(pending.empty() && seen == edges, "prefix and tuple coverage");
        if (beta)
            check(rank.size() == keys.size(), "stream reused rank cache");
        if (beta)
            check(later, "unequal-width second leaf direct domain");
        if (expected == 12)
            check(mixed && allowed_zero, "allowed zeros and same-species mixed partners");
        check(result.candidates == std::ssize(candidates) &&
                  result.transformed == std::ssize(retained) &&
                  result.forbidden == std::ssize(candidates) - std::ssize(retained),
              "union counts");
        check(result.plan.batch_width == width && result.plan.peak_payload_bytes == peak &&
                  payload.peak == peak && payload.live == 0,
              "measured payload");
        std::cout << scalar_traits<R>::name << " K=" << k << " width=" << result.plan.batch_width
                  << " peak=" << peak << " edges=" << seen.size() << " tuples=" << direct.size()
                  << " leaves=" << retained.size() << '/' << candidates.size() << '\n';
    }
}

// Form the AO tensor before assigning any orbital labels. On a triangle
// average a generic symmetric pair form over site permutations. On a
// tetrahedron the vertex covectors contain the three p components in M2
// order and a vertex s; the group permutes these four forms. For lines and
// atoms contract like Cartesian components across two s,p sets.
enum class Case { cycle, triangle, methane, signs, line, hf, atom };
template <RealScalar R>
std::vector<R> invariant(Case model, Index k, const sym::PointGroup<R>& group) {
    std::vector<R> eri(static_cast<std::size_t>(k * k * k * k));
    auto accumulate = [&](const Matrix<R>& form) {
        std::size_t pos = 0;
        for (Index l = 0; l < k; ++l)
            for (Index h = 0; h < k; ++h)
                for (Index j = 0; j < k; ++j)
                    for (Index i = 0; i < k; ++i)
                        eri[pos++] += form(i, j) * form(h, l);
    };
    if (model == Case::cycle || model == Case::triangle || model == Case::signs) {
        for (const auto& op : group.operations) {
            Matrix<R> form(k, k);
            for (Index j = 0; j < k; ++j)
                for (Index i = 0; i < k; ++i) {
                    const Index u = 3 * op.permutation.data()[i / 3] + i % 3,
                                v = 3 * op.permutation.data()[j / 3] + j % 3;
                    form(u, v) =
                        math::from_integer<R>(((i + 1) * (j + 1) + i + j) % 11 - 5) / R(16);
                }
            accumulate(form);
        }
    } else if (model == Case::methane) {
        for (Index site = 0; site < 4; ++site) {
            const R x = site < 2 ? 1 : -1, y = site % 2 ? -1 : 1;
            const std::array<R, 5> vertex{1, 2, x, x * y, y};
            Matrix<R> form(k, k);
            for (Index i = 0; i < 5; ++i)
                form(5 + site, i) = form(i, 5 + site) = vertex.data()[i] / R(4);
            form(5 + site, 5 + site) = 1;
            accumulate(form);
        }
    } else {
        Matrix<R> form(k, k);
        for (Index i = 0; i < 4; ++i) {
            form(i, i + 4) = form(i + 4, i) = R(1) / R(2);
            form(i, i) = form(i + 4, i + 4) = R(1) / R(4);
        }
        accumulate(form);
    }
    return eri;
}

template <RealScalar R>
Model<R> orbitals(const sym::Adaptation<R>& a, const Matrix<R>& s,
                  const std::vector<std::size_t>& order, Index occupied, bool flip = false) {
    const Index k = s.rows();
    Model<R> m{Matrix<R>(k, k), {}, occupied, {}};
    IDs next(a.blocks.size());
    for (auto t : order) {
        const auto& b = a.blocks[t];
        const Index copy = next[t]++;
        for (Index row = 0; row < b.dimension; ++row) {
            const Index p = std::ssize(m.labels);
            m.labels.push_back({t, copy, row});
            for (Index i = 0; i < k; ++i) {
                if (b.paired) {
                    // Realify diag(1,i,1) times I-2*ones/3 on three copies.
                    // This mixes different copies AND real/imaginary rows.
                    for (Index u = 0; u < 3; ++u) {
                        const R factor = R(u == copy ? 1 : 0) - R(2) / R(3);
                        const Index r = u == 1 ? 1 - row : row;
                        m.c(i, p) += a.coefficients(i, b.offset + 3 * r + u) * factor *
                                     R(u == 1 && row == 1 ? -1 : 1);
                    }
                } else
                    m.c(i, p) = a.coefficients(i, b.offset + row * b.copies + copy) *
                                R(flip && p == 0 ? -1 : 1);
            }
        }
    }
    check(std::ssize(m.labels) == k, "model labels");
    m.spin = slices<R>(s, m.c, occupied, {}, &a, m.labels);
    return m;
}

template <RealScalar R> void exercise(Case model) {
    io::SystemInput<R> input;
    const bool tri = model == Case::cycle || model == Case::triangle;
    if (tri)
        input.geometry.atoms = {
            {"He", {-1, 0, 0}}, {"He", {1, 0, 0}}, {"He", {0, math::sqrt(R(3)), 0}}};
    else if (model == Case::methane)
        input.geometry.atoms = {{"C", {0, 0, 0}},
                                {"H", {1, 1, 1}},
                                {"H", {1, -1, -1}},
                                {"H", {-1, 1, -1}},
                                {"H", {-1, -1, 1}}};
    else if (model == Case::hf)
        input.geometry.atoms = {{"H", {0, 0, -1}}, {"F", {0, 0, 1}}};
    else if (model == Case::atom)
        input.geometry.atoms = {{"He", {0, 0, 0}}};
    else
        input.geometry.atoms = {{"H", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto mol = mahoqc::system::make_molecule(input);
    auto group = sym::detect(mol);
    if (tri) {
        sym::Indices generators;
        Index id = 0;
        for (const auto& op : group.operations) {
            if (op.normal_sign == 1 &&
                (model == Case::triangle || op.permutation == sym::Indices{1, 2, 0}))
                generators.push_back(id);
            ++id;
        }
        group = sym::select_subgroup(group, generators);
        check(group.name == (model == Case::cycle ? "C3" : "C3v"), "triangle group");
    }
    if (model == Case::signs)
        group = sym::select_subgroup(group, std::string("D2h"));
    basis::BasisInput basis_input;
    basis_input.functions = basis::FunctionKind::spherical;
    for (Index i = 0; i < std::ssize(mol.nuclei()); ++i) {
        std::vector<int> degrees{0, 1};
        if (tri || model == Case::signs)
            degrees = {0, 0, 0};
        if (model == Case::methane)
            degrees = i ? std::vector<int>{0} : std::vector<int>{0, 0, 1};
        if (model == Case::atom)
            degrees = {0, 1, 0, 1};
        int power = 1;
        for (int l : degrees)
            basis_input.shells.push_back({i, l, {std::to_string(power++)}, {"1"}, "basis"});
    }
    basis::DataUse use;
    const auto basis_set = basis::make_basis_set(mol, basis_input, {}, use);
    const Index k = basis_set.function_count(basis_input.functions);
    auto s = eye<R>(k);
    const auto catalogue = sym::decompose(group);
    const auto adapted = sym::adapt(group, catalogue, basis_set, s, s);
    const auto& blocks = adapted.blocks;
    check(adapted.class_sizes.size() == group.classes.size(), "class count");
    for (std::size_t c = 0; c < group.classes.size(); ++c)
        check(adapted.class_sizes[c] == std::ssize(group.classes[c]), "class size");
    Ranks<R> rank(&adapted, &catalogue);
    std::vector<std::size_t> populated, order;
    for (std::size_t t = 0; t < blocks.size(); ++t) {
        const auto& b = blocks[t];
        if (!group.continuous)
            check(std::get<sym::FiniteSpecies>(b.descriptor).catalogue_index == t, "finite index");
        if (b.copies)
            populated.push_back(t);
    }
    Index occupied = 3;
    if (model == Case::line) {
        check(group.name == "Dinfh" && blocks.size() == 4, "Dinfh species");
        for (std::size_t t = 0; t < 4; ++t) {
            const auto d = std::get<sym::AxialSpecies>(blocks[t].descriptor);
            check(d.frequency == Index(t / 2) && d.inversion == (t % 2 ? -1 : 1) &&
                      d.mirror == (t < 2 ? std::optional(1) : std::nullopt),
                  "axial descriptor");
        }
        order = {0, 2, 1, 3, 1, 0};
        occupied = 4;
    } else if (model == Case::hf) {
        check(group.name == "Cinfv" && blocks.size() == 2, "Cinfv species");
        for (std::size_t t = 0; t < 2; ++t) {
            const auto d = std::get<sym::AxialSpecies>(blocks[t].descriptor);
            check(d.frequency == Index(t) && !d.inversion &&
                      d.mirror == (t ? std::nullopt : std::optional(1)), "Cinfv descriptor");
        }
        order = {0, 1, 0, 0, 1, 0};
        occupied = 4;
    } else {
        check(populated.size() == 2, "two populated species");
        auto [lo, hi] = std::pair{populated[0], populated[1]};
        if (blocks[lo].dimension > blocks[hi].dimension)
            std::swap(lo, hi);
        if (model == Case::methane) {
            check(group.name == "Td" && lo == 1 && hi == 4, "methane catalogue gaps");
            order = {lo, hi, lo, hi, lo};
            occupied = 5;
        } else if (model == Case::atom) {
            check(std::get<sym::AtomicSpecies>(blocks[hi].descriptor).degree == 1, "atomic degree");
            order = {lo, hi, hi, lo};
            occupied = 4;
        } else if (model == Case::signs)
            order = {lo, hi, lo, hi, lo, hi};
        else {
            check(rank({hi, hi, hi, hi}) == (model == Case::cycle ? 6 : 3), "four planes");
            order = {lo, hi, hi, lo, hi, lo};
        }
    }
    const auto alpha = orbitals(adapted, s, order, occupied);
    const auto eri = invariant(model, k, group);
    auto allowed = [&](Quartet key) {
        int vector = 0, odd = 0;
        for (auto t : key) {
            if (model == Case::signs)
                vector += int(t == populated.back());
            else
                vector += int(blocks[t].dimension > 1);
            if (model == Case::line)
                odd += int(t % 2);
        }
        if (tri || model == Case::methane)
            return vector != 1;
        return vector % 2 == 0 && odd % 2 == 0;
    };
    if (model == Case::signs) {
        const auto beta = orbitals(adapted, s, order, 2, true);
        compare<R>(eri, alpha, &beta, rank, allowed);
    } else
        compare<R>(eri, alpha, nullptr, rank, allowed,
                   tri || model == Case::methane ? 12 : model == Case::hf ? 8 : -1);
}

template <RealScalar R> void run() {
    coefficient_dots<R>();
    ranks<R>();
    frames<R>();
    metric_limits<R>();
    frozen_copies<R>();
    for (auto model :
         {Case::signs, Case::cycle, Case::triangle, Case::methane, Case::line, Case::hf, Case::atom})
        exercise<R>(model);
    // Only AB is eligible, with one net plane. No AO read or payload.
    sym::Adaptation<R> axial;
    axial.blocks = {{"", 1, 2, 0, false, sym::AxialSpecies{0, {}, 1}},
                    {"", 2, 1, 2, false, sym::AxialSpecies{1, {}, {}}}};
    sym::SpeciesSet<R> rule;
    Ranks<R> mask(&axial, &rule);
    SpinSlices<R> alpha{eye<R>(4), {{0, {0}}}, {{0, {1}}}};
    SpinSlices<R> beta{eye<R>(4), {{0, {0}}}, {{1, {2, 3}}}};
    Payload none{0};
    const auto omitted = stream<R>({}, alpha, &beta, mask, none, {});
    check(omitted.candidates == 1 && omitted.forbidden == 1 && !omitted.transformed &&
              !omitted.plan.batch_width && !none.peak,
          "all forbidden");
    const auto id = eye<R>(3);
    auto empty = slices<R>(id, id, 0, {}, nullptr, {});
    Ranks<R> off(nullptr, nullptr);
    Payload payload{0};
    const auto result = stream<R>({}, empty, nullptr, off, payload, {});
    check(!result.candidates && !result.plan.batch_width && !result.plan.peak_payload_bytes,
          "empty work");
}
} // namespace

int main(int argc, char**) {
    try {
        establish_numerical_context({.mpfr_precision_bits = argc > 1 ? 512 : 256});
        if (argc == 1) {
            coefficient_range<Binary32>();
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

// The neutral measurements of mahoqc/posthf/reference.hpp (docs/design/cc.md,
// "Neutral interfaces"). The expected values are short exact numbers worked
// out by hand from the definitions, not output of the module.
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/posthf/reference.hpp"

#include "../../linalg/tests/weak_orbital.hpp"

#include <initializer_list>
#include <iostream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using linalg::Matrix;
using linalg::Vector;
using enum ReferenceStatus;
using IDs = std::vector<Index>;

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}
template <RealScalar R> Vector<R> vec(std::initializer_list<R> values) {
    Vector<R> v(std::ssize(values));
    Index i = 0;
    for (const R& x : values)
        v(i++) = x;
    return v;
}
template <RealScalar R> R infinity() { return math::adjacent(scalar_traits<R>::largest(), true); }

// The results own their data, so the arguments may be temporaries here.
template <RealScalar R> ReferenceDefect<R> metric(const Matrix<R>& c, const Matrix<R>& s) {
    return metric_defect<R>(c, s);
}
template <RealScalar R>
ReferenceDefect<R> energy(const Matrix<R>& c, const Matrix<R>& f, const Vector<R>& e) {
    return energy_defect<R>(c, f, e);
}
template <RealScalar R> ReferenceGap<R> gap_of(const Vector<R>& e, Index occupied) {
    return reference_gap<R>(e, occupied);
}
template <RealScalar R>
CoreSelection<R> core_of(const Vector<R>& e, Index occupied, Index count,
                         std::span<const scf::OrbitalLabel> labels = {}) {
    return select_core<R>(e, occupied, count, labels);
}

template <RealScalar R> void convergence() {
    std::vector<scf::Iteration<R>> rows;
    check(!achieved_convergence<R>(rows), "no history");
    rows.push_back({1, R(-1), std::nullopt, R(1) / R(2)});
    check(!achieved_convergence<R>(rows), "first row has no change");
    rows.push_back({2, R(-2), R(-1), R(1) / R(4)});
    rows.push_back({3, R(-2), R(-3) / R(8), R(1) / R(16)});
    const auto a = achieved_convergence<R>(rows);
    check(a && a->energy_change == R(3) / R(8) && a->residual == R(1) / R(16), "last row");
}

// Two of three AO functions. With u the defect matrix is u * [[1,2],[2,0]],
// whose Frobenius norm is 3u.
template <RealScalar R> void defects() {
    Matrix<R> c(3, 2);
    c(0, 0) = c(1, 1) = R(1);
    const auto shifted = [](const R& u, const R& first, const R& second) -> Matrix<R> {
        Matrix<R> m(3, 3);
        m(0, 0) = first + u;
        m(1, 1) = second;
        m(0, 1) = m(1, 0) = R(2) * u;
        m(2, 2) = R(1000); // outside the span of c
        return m;
    };
    const R u = R(1) / R(8);
    const ReferenceDefect<R> overlap = metric<R>(c, shifted(u, R(1), R(1)));
    check(overlap.status == measured && overlap.value == R(3) * u, "metric defect");
    const Vector<R> e = vec<R>({R(-1), R(2)});
    const ReferenceDefect<R> fock = energy<R>(c, shifted(u, R(-1), R(2)), e);
    check(fock.status == measured && fock.value == R(3) * u, "defect against given energies");
    // The operator is diagonal here: only the given energies differ, by 3u and 4u.
    const ReferenceDefect<R> given =
        energy<R>(c, shifted(R(0), R(-1), R(2)), vec<R>({R(-1) + R(3) * u, R(2) - R(4) * u}));
    check(given.status == measured &&
              math::abs(R(given.value - R(5) * u)) <= R(8) * scalar_traits<R>::epsilon() * u,
          "energies are not recomputed");
    check(metric<R>(c, shifted(R(0), R(1), R(1))).value == R(0), "exact zero");

    // Squares of these entries leave the range of the type; the norm does not.
    const Vector<R> zero = vec<R>({R(0), R(0)});
    for (const R& v :
         {R(scalar_traits<R>::smallest_normal() * R(4)), R(scalar_traits<R>::largest() / R(8))}) {
        const ReferenceDefect<R> d = energy<R>(c, shifted(v, R(0), R(0)), zero);
        check(d.status == measured && d.value == R(3) * v, "scaled norm");
    }
    auto big = shifted(R(0), R(0), R(0));
    big(0, 1) = big(1, 0) = scalar_traits<R>::largest();
    check(energy<R>(c, big, zero).status == nonfinite_result, "norm overflow");
    big(0, 1) = big(1, 0) = infinity<R>();
    check(energy<R>(c, big, zero).status == nonfinite_entry &&
              metric<R>(c, big).status == nonfinite_entry,
          "nonfinite operator");

    check(metric<R>(c, Matrix<R>(2, 2)).status == inconsistent &&
              metric<R>(c, Matrix<R>(3, 2)).status == inconsistent &&
              energy<R>(c, Matrix<R>(3, 3), vec<R>({R(0)})).status == inconsistent,
          "shapes");
    const ReferenceDefect<R> none = metric<R>(Matrix<R>(3, 0), shifted(R(0), R(1), R(1)));
    check(none.status == measured && none.value == R(0), "no orbitals");
}

// SCF-EQ-104: metric_defect accepts the weak orbital, which a written product refuses.
template <RealScalar R> void weak_orbital() {
    const test::WeakOrbital<R> weak;
    const R limit = linalg::metric_limit<R>(weak.spectrum, 2).value();
    const ReferenceDefect<R> found = metric<R>(weak.vectors, weak.overlap);
    // SCF-EQ-113 allows 0.19 of the limit.
    check(found.status == measured && found.value <= limit / R(5), "weak orbital");
    check(test::written_defect<R>(weak.overlap, weak.vectors, 0) > R(5) / R(2) * limit,
          "the written product shows no loss: the test is empty");
}

template <RealScalar R> void gaps() {
    const Vector<R> e = vec<R>({R(-3), R(1) / R(2), R(-1), R(4), R(2), R(3)});
    const ReferenceGap<R> gap = gap_of<R>(e, 3);
    check(gap.status == measured && gap.value == R(3) / R(2), "unsorted classes");
    check(gap_of<R>(e, 1).value == R(2), "one occupied orbital");
    for (Index occupied : {0, 6}) {
        const ReferenceGap<R> empty = gap_of<R>(e, occupied);
        check(empty.status == measured && !empty.value, "empty class");
    }
    const ReferenceGap<R> unbound = gap_of<R>(vec<R>({}), 0);
    check(unbound.status == measured && !unbound.value, "no orbitals");
    check(gap_of<R>(vec<R>({R(1), R(-1)}), 1).value == R(-2), "negative gap is a value");
    check(gap_of<R>(vec<R>({R(1), R(1)}), 1).value == R(0), "zero gap is a value");
    for (Index occupied : {-1, 7})
        check(gap_of<R>(e, occupied).status == inconsistent, "occupied count");
    const R top = scalar_traits<R>::largest();
    check(gap_of<R>(vec<R>({R(-top), top}), 1).status == nonfinite_result, "gap overflow");
    const R nan = infinity<R>() - infinity<R>();
    check(gap_of<R>(vec<R>({R(0), nan, R(1)}), 2).status == nonfinite_entry,
          "NaN must not be skipped");
}

template <RealScalar R> void cores() {
    // The virtual level below every occupied one is never frozen.
    const Vector<R> e = vec<R>({R(0), R(-5), R(2), R(-5), R(1), R(-9), R(8)});
    const auto expect = [&](Index count, const IDs& frozen, std::optional<R> gap) {
        const CoreSelection<R> s = core_of<R>(e, 5, count);
        check(s.status == measured && s.frozen == frozen && s.gap == gap && !s.splits_copy,
              "core selection");
    };
    expect(0, {}, std::nullopt);
    expect(1, {1}, R(0)); // unresolved cut: the value is left to the caller's limit
    expect(2, {1, 3}, R(5));
    expect(3, {0, 1, 3}, R(1));
    expect(4, {0, 1, 3, 4}, R(1));
    expect(5, {0, 1, 2, 3, 4}, std::nullopt);
    const CoreSelection<R> empty = core_of<R>(e, 0, 0);
    check(empty.status == measured && empty.frozen.empty() && !empty.gap, "empty spin");
    check(core_of<R>(e, 5, 6).status == inconsistent &&
              core_of<R>(e, 5, -1).status == inconsistent &&
              core_of<R>(e, 8, 1).status == inconsistent,
          "counts");
    const R top = scalar_traits<R>::largest();
    check(core_of<R>(vec<R>({R(-top), top}), 2, 1).status == nonfinite_result, "cut overflow");
    check(core_of<R>(vec<R>({R(0), infinity<R>()}), 1, 1).status == nonfinite_entry,
          "nonfinite energy");

    // Two spins with their own energies, as semicanonical ROHF orbitals have:
    // the same count takes different orbitals.
    check(core_of<R>(vec<R>({R(-7), R(-6), R(1)}), 2, 1).frozen == IDs{0} &&
              core_of<R>(vec<R>({R(-5), R(-6), R(1)}), 2, 1).frozen == IDs{1},
          "one selection per spin");
}

template <RealScalar R> void copies() {
    // One-row copy, a copy of two rows, one-row copy; the last one is virtual.
    const std::vector<scf::OrbitalLabel> labels{{0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {0, 1, 0}};
    const Vector<R> e = vec<R>({R(-4), R(-2), R(-2), R(0)});
    const auto cut = [&](const Vector<R>& energies, Index count) -> CoreSelection<R> {
        return core_of<R>(energies, 3, count, labels);
    };
    check(!cut(e, 1).splits_copy && cut(e, 1).gap == R(2), "cut between copies");
    const CoreSelection<R> split = cut(e, 2);
    check(split.status == measured && split.splits_copy && split.gap == R(0) &&
              split.frozen == IDs{0, 1},
          "split degenerate copy");
    const CoreSelection<R> separated = cut(vec<R>({R(-4), R(-3), R(-2), R(0)}), 2);
    check(separated.splits_copy && separated.gap == R(1), "a split is independent of the gap");
    check(cut(vec<R>({R(-4), R(-2), R(-3), R(0)}), 2).splits_copy, "second row frozen first");
    check(!cut(e, 3).splits_copy && !cut(e, 3).gap && !cut(e, 0).splits_copy, "no cut");
    const std::span<const scf::OrbitalLabel> few(labels.data(), 3);
    check(core_of<R>(e, 3, 1, few).status == inconsistent, "label count at a cut");
    check(core_of<R>(e, 3, 0, few).status == measured, "labels are read only at a cut");
}

template <RealScalar R> void run() {
    convergence<R>();
    defects<R>();
    weak_orbital<R>();
    gaps<R>();
    cores<R>();
    copies<R>();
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

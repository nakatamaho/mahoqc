// Tests of linalg/metric.hpp: SCF-EQ-006, SCF-EQ-104, SCF-EQ-110 and the two limits
// (docs/design/linear-algebra.md, "Orthonormality in a metric"). Every expected number is
// worked out by hand from the stored numbers; the powers of two make most of them exact.
#include "test_support.hpp"
#include "weak_orbital.hpp"

#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <initializer_list>
#include <type_traits>
#include <utility>

namespace {
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::linalg::Matrix;
using mahoqc::linalg::Vector;
namespace linalg = mahoqc::linalg;
namespace math = mahoqc::math;

template <RealScalar Real> Vector<Real> vector(std::initializer_list<Real> values) {
    Vector<Real> result(static_cast<Index>(values.size()));
    Index i = 0;
    for (const Real& x : values) {
        result(i++) = x;
    }
    return result;
}

// One row times a column of ones.
template <RealScalar Real> Real accurate_sum(std::initializer_list<Real> terms) {
    const Index n = static_cast<Index>(terms.size());
    Matrix<Real> row(1, n), ones(n, 1);
    Index i = 0;
    for (const Real& x : terms) {
        ones(i, 0) = Real(1);
        row(0, i++) = x;
    }
    return linalg::multiply_accurate<Real>(row, ones)(0, 0);
}

template <RealScalar Real> void test_accurate_product() {
    const Real e = scalar_traits<Real>::epsilon(), one(1), u = e / Real(2);
    // The error of a sum, for both orders of size in one addition.
    MAHOQC_CHECK(accurate_sum<Real>({one, Real(e * e), Real(-one)}) == Real(e * e));
    MAHOQC_CHECK(accurate_sum<Real>({Real(e * e), one, Real(-one)}) == Real(e * e));
    // SCF-EQ-110: the second sum is rounded as well, so that u^2 is lost here.
    MAHOQC_CHECK(accurate_sum<Real>({one, u, Real(u * u), Real(-one), Real(-u)}) == Real(0));
    // The error of a product: (1 + e)^2 - (1 + 2 e) = e^2. A loop gives zero.
    Matrix<Real> a(1, 2), b(2, 1);
    a(0, 0) = one + e, a(0, 1) = Real(-1);
    b(0, 0) = one + e, b(1, 0) = one + Real(2) * e;
    MAHOQC_CHECK(linalg::multiply_accurate<Real>(a, b)(0, 0) == Real(e * e));
    MAHOQC_CHECK(mahoqc::test::written_product<Real>(a, b)(0, 0) == Real(0));

    // Shapes: (2 x 3) (3 x 4) of small integers, as blocks of larger matrices.
    Matrix<Real> left(5, 4), right(6, 5);
    for (Index j = 0; j < 4; ++j) {
        for (Index i = 0; i < 5; ++i) {
            left(i, j) = Real(static_cast<int>(1 + i + 5 * j));
        }
    }
    for (Index j = 0; j < 5; ++j) {
        for (Index i = 0; i < 6; ++i) {
            right(i, j) = Real(static_cast<int>(i * j - 3));
        }
    }
    const auto c = linalg::multiply_accurate<Real>(left.block(2, 1, 2, 3), right.block(1, 1, 3, 4));
    MAHOQC_CHECK(c.rows() == 2 && c.columns() == 4);
    for (Index j = 0; j < 4; ++j) {
        for (Index i = 0; i < 2; ++i) {
            int sum = 0;
            for (Index l = 0; l < 3; ++l) {
                sum += static_cast<int>((1 + (i + 2) + 5 * (l + 1)) * ((l + 1) * (j + 1) - 3));
            }
            MAHOQC_CHECK(c(i, j) == Real(sum));
        }
    }
    const Matrix<Real> no_rows(0, 3), no_columns(2, 0), nothing(0, 4);
    const Matrix<Real> three(3, 2);
    MAHOQC_CHECK(linalg::multiply_accurate<Real>(no_rows, three).rows() == 0);
    MAHOQC_CHECK(linalg::multiply_accurate<Real>(three, no_columns).columns() == 0);
    const auto zero = linalg::multiply_accurate<Real>(no_columns, nothing); // no terms
    MAHOQC_CHECK(zero.rows() == 2 && zero.columns() == 4 && zero(1, 3) == Real(0));
    MAHOQC_CHECK_THROWS(linalg::multiply_accurate<Real>(b, b), ErrorKind::internal_error);
}

// The accurate product measures the weak orbital, a written loop refuses it.
template <RealScalar Real> void test_weak_orbital() {
    const mahoqc::test::WeakOrbital<Real> weak;
    const Real e = scalar_traits<Real>::epsilon();
    const Real limit = linalg::metric_limit<Real>(weak.spectrum, 2).value();
    MAHOQC_CHECK(limit > Real(Real(2364) * e) && limit < Real(Real(2365) * e));
    const auto image = linalg::multiply_accurate<Real>(weak.overlap, weak.vectors);
    // The exact defects are below 1.3 e. SCF-EQ-113 with K = 2 allows the ordinary second product
    // 3/2 e (s_max + s_min)^(1/2) (1/s_max + 1/s_min)^(1/2) = 444 e, 0.19 of the limit.
    MAHOQC_CHECK(linalg::gram_defect<Real>(weak.vectors, image).value() <= Real(Real(444) * e));
    MAHOQC_CHECK(mahoqc::test::written_defect<Real>(weak.overlap, weak.vectors, 0) >
                 Real(Real(5) / Real(2) * limit));
}

// S = 1 and x = 1 + t, t = 2^-6: X^T X - 1 = 2 t + t^2 and x' = 1 - 3 t^2 / 2 - t^3 / 2, exact in
// every type, with a defect of about 3 t^2. One step is taken always and the second only if the
// target asks for it; it leaves about 27 t^4 / 4.
template <RealScalar Real> void test_number_of_steps() {
    const Real t = Real(1) / Real(64);
    const Real once = Real(1) - Real(3) * t * t / Real(2) - t * t * t / Real(2);
    const auto run = [&](const Real& target) {
        Matrix<Real> s(1, 1), x(1, 1);
        s(0, 0) = Real(1);
        x(0, 0) = Real(1) + t;
        return linalg::orthonormalize<Real>(s, std::move(x), target);
    };
    const Real four = Real(4) * t * t;
    for (const Real& target : {Real(1), four}) { // also if the input meets the target
        const auto frame = run(target);
        MAHOQC_CHECK(frame.vectors(0, 0) == once && frame.image(0, 0) == once);
        MAHOQC_CHECK(frame.defect > Real(Real(2) * t * t) && frame.defect < four);
    }
    const linalg::MetricFrame<Real> twice = run(Real(Real(2) * t * t));
    MAHOQC_CHECK(twice.vectors(0, 0) > once && twice.defect < Real(Real(7) * t * t * t * t));
}

// S = [1, 1 - d; 1 - d, 1] has the eigenvalues d and 2 - d and the condition number
// (2 - d) / d. Mixed, rotated and stretched vectors are corrected to the rounding of
// their elements, e sqrt(condition). The stretch by e^(1/4) leaves 3 sqrt(e) after the first
// step and needs the second.
template <RealScalar Real> void test_correction() {
    const Real e = scalar_traits<Real>::epsilon();
    const Real d = Real(1) / Real(4096);
    Matrix<Real> s(2, 2), x(2, 2);
    s(0, 0) = s(1, 1) = Real(1);
    s(0, 1) = s(1, 0) = Real(1) - d;
    const Real p = Real(1) / math::sqrt(Real(Real(2) * (Real(2) - d)));
    const Real m = Real(1) / math::sqrt(Real(Real(2) * d));
    const Real cosine = Real(3) / Real(5), sine = Real(4) / Real(5);
    const Real stretch = Real(1) + math::sqrt(Real(math::sqrt(e)));
    for (Index i = 0; i < 2; ++i) {
        const Real odd = i == 0 ? m : Real(-m);
        x(i, 0) = (cosine * p + sine * odd) * stretch;
        x(i, 1) = cosine * odd - sine * p;
    }
    const Vector<Real> spectrum = vector<Real>({d, Real(2) - d});
    const auto limit = linalg::metric_limit<Real>(spectrum, 2);
    MAHOQC_CHECK(limit.has_value());
    const Matrix<Real> start = x.clone();
    const linalg::MetricFrame<Real> fixed =
        linalg::orthonormalize<Real>(s, std::move(x), Real(*limit / Real(2)));
    // sqrt(condition) = 90.5; the limit is 8 e of it, and the defect stays below 2 e of it.
    MAHOQC_CHECK(fixed.defect <= Real(Real(181) * e) && *limit > Real(Real(720) * e) &&
                 *limit < Real(Real(728) * e));
    // The span, here also the vectors: the first one shrinks, the second one stays.
    for (Index i = 0; i < 2; ++i) {
        MAHOQC_CHECK(math::abs(Real(fixed.vectors(i, 0) * stretch - start(i, 0))) <=
                     Real(Real(256) * e * m));
        MAHOQC_CHECK(math::abs(Real(fixed.vectors(i, 1) - start(i, 1))) <= Real(Real(256) * e * m));
    }
    const auto image = linalg::multiply_accurate<Real>(s, fixed.vectors);
    for (Index j = 0; j < 2; ++j) {
        MAHOQC_CHECK(fixed.image(0, j) == image(0, j) && fixed.image(1, j) == image(1, j));
    }
}

// The update X E / 2 is formed first and subtracted once (SCF-EQ-106): bit for bit the step
// written out here, for a frame of two columns whose defect needs one step.
template <RealScalar Real> void test_storage() {
    mahoqc::test::WeakOrbital<Real> weak;
    Matrix<Real> x = weak.vectors.clone();
    const Real shift = math::sqrt(scalar_traits<Real>::epsilon());
    for (Index i = 0; i < 2; ++i) {
        x(i, 1) += shift * x(i, 0);
    }
    const auto image = linalg::multiply_accurate<Real>(weak.overlap, x);
    Matrix<Real> error(2, 2), update(2, 2), expected = x.clone();
    linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1), x, image,
                     Real(0), error);
    error(0, 0) -= Real(1);
    error(1, 1) -= Real(1);
    linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(1), x, error, Real(0),
                     update);
    for (Index j = 0; j < 2; ++j) {
        for (Index i = 0; i < 2; ++i) {
            expected(i, j) -= update(i, j) / Real(2);
        }
    }
    const linalg::MetricFrame<Real> found = linalg::orthonormalize<Real>(weak.overlap, std::move(x), Real(1));
    for (Index j = 0; j < 2; ++j) {
        MAHOQC_CHECK(found.vectors(0, j) == expected(0, j) && found.vectors(1, j) == expected(1, j));
    }
}

// A step at the rounding level may not make the result worse, and a tie keeps the input.
template <RealScalar Real> void test_no_worse_step() {
    int worse = 0, tied = 0;
    for (int n = 2; n < 200; ++n) {
        Matrix<Real> s(1, 1), x(1, 1);
        s(0, 0) = Real(n);
        const Real start = Real(1) / math::sqrt(Real(n));
        const auto defect = [&](const Real& value) -> Real {
            x(0, 0) = value;
            const auto image = linalg::multiply_accurate<Real>(s, x);
            return linalg::gram_defect<Real>(x, image).value();
        };
        // The step as such, without the comparison.
        const Real before = defect(start);
        const Real error = start * linalg::multiply_accurate<Real>(s, x)(0, 0) - Real(1);
        const Real update = start * error;
        const Real moved = start - update / Real(2);
        const Real after = defect(moved);
        x(0, 0) = start;
        const auto kept = linalg::orthonormalize<Real>(s, std::move(x), Real(1));
        x = Matrix<Real>(1, 1);
        if (after < before) {
            MAHOQC_CHECK(kept.vectors(0, 0) == moved && kept.defect == after);
        } else {
            MAHOQC_CHECK(kept.vectors(0, 0) == start && kept.defect == before);
            worse += after > before ? 1 : 0;
            tied += after == before && moved != start ? 1 : 0;
        }
    }
    MAHOQC_CHECK(worse > 0 && tied > 0); // both comparisons are needed
}

template <RealScalar Real> void test_gram_defect() {
    Matrix<Real> x(2, 2), y(2, 2);
    x(0, 0) = x(1, 1) = y(1, 1) = Real(1);
    y(0, 0) = Real(4); // the Gram matrix minus one is [3, 4; 0, 0]
    y(0, 1) = Real(4);
    MAHOQC_CHECK(linalg::gram_defect<Real>(x, y) == Real(5));
    // The square of the defect leaves the range, the defect does not.
    const Real big = scalar_traits<Real>::largest() / Real(16);
    y(0, 0) = Real(1);
    y(0, 1) = big;
    MAHOQC_CHECK(linalg::gram_defect<Real>(x, y) == big);
    // Finite elements with a norm that is not.
    y(0, 1) = scalar_traits<Real>::largest();
    y(1, 0) = scalar_traits<Real>::largest();
    MAHOQC_CHECK(!linalg::gram_defect<Real>(x, y));
    y(1, 0) = Real(0);
    y(0, 1) = math::adjacent(scalar_traits<Real>::largest(), true);
    MAHOQC_CHECK(!linalg::gram_defect<Real>(x, y));
    MAHOQC_CHECK_THROWS(linalg::orthonormalize<Real>(y, x.clone(), Real(0)),
                        ErrorKind::numerical_failure);
    const Matrix<Real> none(2, 0);
    MAHOQC_CHECK(linalg::gram_defect<Real>(none, none) == Real(0));
    MAHOQC_CHECK_THROWS(linalg::gram_defect<Real>(x, none), ErrorKind::internal_error);
}

template <RealScalar Real> void test_limits() {
    const Real e = scalar_traits<Real>::epsilon(), one(1);
    const auto metric = [](const Vector<Real>& s, Index n) { return linalg::metric_limit<Real>(s, n); };
    const auto invariance = [](const Vector<Real>& s, Index n) {
        return linalg::invariance_limit<Real>(s, n);
    };
    const auto linear = [&](int k) -> Real {
        return Real(32 * k) * e / (Real(1) - Real(k) * e);
    };
    // One function, and equal eigenvalues.
    MAHOQC_CHECK(metric(vector<Real>({Real(7)}), 1) == linear(1) &&
                 invariance(vector<Real>({Real(7)}), 1) == e);
    MAHOQC_CHECK(metric(vector<Real>({one, one, one}), 3) == linear(3) &&
                 invariance(vector<Real>({one, one, one}), 3) == e);
    // The fixture of docs/verification/scf.md: K = 4, n = 3, condition 112. K counts the dropped
    // eigenvalue, the condition number does not. A dropped one may be zero or negative.
    const Real tiny = one / Real(1073741824), seven = Real(7) / Real(4);
    for (const Real& dropped : {tiny, Real(0), Real(-tiny)}) {
        const Vector<Real> s = vector<Real>({dropped, one / Real(64), one, seven});
        MAHOQC_CHECK(metric(s, 3) == linear(4) && invariance(s, 3) == Real(Real(112) * e));
        MAHOQC_CHECK(metric(s, 1) == linear(4) && invariance(s, 1) == e);
        MAHOQC_CHECK(invariance(s, 2) == Real(seven * e)); // below the metric limit
    }
    // The change from a_K = 128 e / (1 - 4 e) to 8 e sqrt(condition) at 16^2 for K = 4.
    MAHOQC_CHECK(metric(vector<Real>({Real(0), one / Real(256), one, one}), 3) == linear(4));
    MAHOQC_CHECK(metric(vector<Real>({Real(0), one / Real(289), one, one}), 3) > linear(4));
    MAHOQC_CHECK(metric(vector<Real>({Real(0), one / Real(1024), one, one}), 3) ==
                 Real(Real(256) * e));
    MAHOQC_CHECK(invariance(vector<Real>({Real(0), one / Real(1024), one, one}), 3) ==
                 Real(Real(1024) * e));
    // The limit 1/4 itself is refused: condition numbers 1/(32 e)^2 and 1/(4 e).
    MAHOQC_CHECK(!metric(vector<Real>({Real(Real(1024) * e * e), one}), 2));
    MAHOQC_CHECK(metric(vector<Real>({Real(Real(1032) * e * e), one}), 2).has_value());
    MAHOQC_CHECK(!invariance(vector<Real>({Real(Real(4) * e), one}), 2));
    MAHOQC_CHECK(invariance(vector<Real>({Real(Real(5) * e), one}), 2) == Real(one / Real(5)));
    // Between the two: vectors can be tested, actions cannot.
    MAHOQC_CHECK(metric(vector<Real>({e, one}), 2).has_value());
    // A condition number out of range.
    const Real largest = scalar_traits<Real>::largest();
    MAHOQC_CHECK(!metric(vector<Real>({Real(one / largest), largest}), 2) &&
                 !invariance(vector<Real>({Real(one / largest), largest}), 2));
}

// Data that are no spectrum give no limit, never a wider one.
template <RealScalar Real> void test_malformed_spectrum() {
    const Real infinite = math::adjacent(scalar_traits<Real>::largest(), true);
    const Real nan = infinite - infinite;
    const auto none = [](std::initializer_list<Real> values, Index rank) {
        const Vector<Real> s = vector<Real>(values);
        return !linalg::metric_limit<Real>(s, rank) && !linalg::invariance_limit<Real>(s, rank);
    };
    const Real one(1), tiny = Real(1) / Real(64);
    MAHOQC_CHECK(!none({tiny, one, one}, 3));
    for (const Index rank : {Index(-1), Index(0), Index(4)}) {
        MAHOQC_CHECK(none({tiny, one, one}, rank));
    }
    MAHOQC_CHECK(none({}, 0) && none({}, 1));
    MAHOQC_CHECK(none({Real(-1), one, one}, 3) && none({Real(0), one, one}, 3)); // retained
    MAHOQC_CHECK(none({one, tiny, one}, 2) && none({one, one, tiny}, 1)); // not ascending
    MAHOQC_CHECK(none({one, tiny, one}, 1)); // also in a dropped place
    for (const Real& bad : {nan, infinite, Real(-infinite)}) {
        for (Index rank = 1; rank < 4; ++rank) {
            MAHOQC_CHECK(none({bad, one, one}, rank) && none({one, bad, one}, rank) &&
                         none({one, one, bad}, rank));
        }
    }
    // K e >= 1 comes before a_K, whose denominator would be zero or negative. In the other types
    // no such spectrum fits the memory.
    if constexpr (std::is_same_v<Real, mahoqc::Binary32>) {
        const auto ones = [](Index k) {
            Vector<Real> s(k);
            for (Index i = 0; i < k; ++i) {
                s(i) = Real(1);
            }
            return s;
        };
        constexpr Index whole = Index{1} << 23;
        for (const Index k : {whole, whole + 2}) {
            const auto s = ones(k);
            MAHOQC_CHECK(!linalg::metric_limit<Real>(s, 1) && !linalg::invariance_limit<Real>(s, 1));
        }
        // 32 K e = 1/4 exactly is above the limit 1/4 by the denominator; 63/64 of it is below.
        const Vector<Real> over = ones(whole / 128), under = ones(whole / 128 / 64 * 63);
        MAHOQC_CHECK(!linalg::metric_limit<Real>(over, 1));
        MAHOQC_CHECK(linalg::metric_limit<Real>(under, 1).has_value());
    }
}

template <RealScalar Real> void test_all() {
    test_accurate_product<Real>();
    test_weak_orbital<Real>();
    test_number_of_steps<Real>();
    test_correction<Real>();
    test_storage<Real>();
    test_no_worse_step<Real>();
    test_gram_defect<Real>();
    test_limits<Real>();
    test_malformed_spectrum<Real>();
}
} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::test::for_each_real_type(
            []<typename Real>(std::type_identity<Real>) { test_all<Real>(); });
    });
}

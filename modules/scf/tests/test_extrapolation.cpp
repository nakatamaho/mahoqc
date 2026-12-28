// The bordered system of DII-EQ-002 for a given Gram matrix
// (mahoqc/scf/extrapolation.hpp). The expected coefficients are the minimizers
// of c^T G c with unit sum, worked out by hand or, for the largest order, with integers.
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/scf/extrapolation.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using namespace mahoqc;
using namespace mahoqc::scf;
using linalg::Matrix;
using enum ExtrapolationStatus;

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

template <RealScalar R> R spectrum_limit() { return R(64) * scalar_traits<R>::epsilon(); }
template <RealScalar R> R sum_limit() { return R(8) * math::sqrt(scalar_traits<R>::epsilon()); }

template <RealScalar R> Extrapolation<R> solve(const Matrix<R>& gram) {
    return extrapolate<R>(gram, spectrum_limit<R>(), sum_limit<R>());
}

template <RealScalar R> Matrix<R> two(const R& a, const R& b, const R& d) {
    Matrix<R> g(2, 2);
    g(0, 0) = a;
    g(0, 1) = g(1, 0) = b;
    g(1, 1) = d;
    return g;
}

// The largest order for each type, written here and not taken from the program.
template <RealScalar R> constexpr Index largest = 30;
template <> constexpr Index largest<Binary32> = 8;
template <> constexpr Index largest<Binary64> = 8;

// The bordered matrices without a factor are of order at most 31 and have condition numbers under
// 200. The bound allows about ten times the condition number in units of e; it is a generous
// allowance for the rounding of the solve, no proof.
template <RealScalar R>
void expect(const Matrix<R>& gram, const std::vector<R>& wanted, const R& factor = R(2048)) {
    const Extrapolation<R> x = solve(gram);
    check(x.status == accepted && x.coefficients.size() == std::ssize(wanted), "not accepted");
    for (Index i = 0; i < x.coefficients.size(); ++i)
        check(math::abs(R(x.coefficients(i) - wanted[static_cast<std::size_t>(i)])) <=
                  factor * scalar_traits<R>::epsilon(),
              "coefficient");
}

// Errors that are the rows of D L in an orthonormal frame, all with one more common component of
// size 2^(near/2) if `near` is positive: L is lower triangular with elements -1, 0, 1 and unit
// diagonal, D_mm = 2^(fall (n - m)), so that D halves each row against the one before if fall = 1.
// The common factor 2^(fall n) keeps the elements integers and does not change the solution. With near = 0 the common component is absent. The Gram matrix is
// D L L^T D, plus 2^near in every element, and is exact. The common component adds the same number
// to c^T G c for every c of unit sum, so that it makes the errors nearly dependent without changing
// the solution, x / sum(x) with L L^T D x = D^-1 1: two triangular solves with integers, exact as
// long as they stay below 2^p. Only the last quotient is rounded.
template <RealScalar R> struct Integers {
    Matrix<R> gram;
    std::vector<R> wanted;

    Integers(Index n, Index near, Index fall) : gram(n, n) {
        const auto l = [](Index i, Index k) -> Index {
            return i == k ? 1 : ((i * i + 2 * k * k + i * k) % 5) / 2 - 1;
        };
        const R two(2), most = math::integer_power(two, Index(scalar_traits<R>::precision()));
        const auto exact = [&](const R& x) -> R {
            check(math::abs(x) < most, "the integers are too long for the type");
            return x;
        };
        const R common = near > 0 ? math::integer_power(two, near) : R(0);
        for (Index i = 0; i < n; ++i)
            for (Index j = 0; j < n; ++j) {
                Index sum = 0;
                for (Index k = 0; k <= std::min(i, j); ++k)
                    sum += l(i, k) * l(j, k);
                gram(i, j) = exact(
                    R(R(sum) * math::integer_power(two, Index(fall * (2 * n - i - j))) + common));
            }
        std::vector<R> y(static_cast<std::size_t>(n)), x(y);
        const auto at = [](std::vector<R>& v, Index i) -> R& {
            return v[static_cast<std::size_t>(i)];
        };
        for (Index i = 0; i < n; ++i) {
            R value = math::integer_power(two, Index(fall * i));
            for (Index k = 0; k < i; ++k)
                value = exact(R(value - R(l(i, k)) * at(y, k)));
            at(y, i) = value;
        }
        R sum(0);
        for (Index i = n; i-- > 0;) {
            R value = at(y, i);
            for (Index k = i + 1; k < n; ++k)
                value = exact(R(value - R(l(k, i)) * at(x, k)));
            at(x, i) = value;
        }
        for (Index i = 0; i < n; ++i) {
            at(x, i) = exact(R(at(x, i) * math::integer_power(two, Index(fall * i))));
            sum = exact(R(sum + at(x, i)));
        }
        for (const R& value : x)
            wanted.push_back(value / sum);
    }
};

// The largest order, well and badly conditioned. `condition` is the ratio of the largest to the
// smallest eigenvalue of the scaled bordered matrix, rounded up by at most 65 %, from a calculation
// with 200 digits.
template <RealScalar R> void largest_order() {
    constexpr Index n = largest<R>;
    const Index p = scalar_traits<R>::precision();
    // Orthogonal errors: c_m is proportional to 1/G_mm. 840 is divisible by 1 to 8 and
    // 2329089562800 by 1 to 30; all integers are exact in the type.
    const long long multiple = n == 8 ? 840 : 2329089562800;
    Matrix<R> diagonal(n, n);
    std::vector<R> wanted;
    long long sum = 0;
    for (long long m = 1; m <= n; ++m)
        sum += multiple / m;
    for (long long m = 1; m <= n; ++m) {
        diagonal(m - 1, m - 1) = R(m);
        wanted.push_back(R(multiple / m) / R(sum));
    }
    expect<R>(diagonal, wanted);
    // The sum of these coefficients to the limit 64 e of the backward error: the rows of the scaled
    // bordered matrix have sums below n + 1, and no element of the solution is above 1/2.
    const Extrapolation<R> orthogonal = solve(diagonal);
    R defect(-1);
    for (Index i = 0; i < n; ++i)
        defect += orthogonal.coefficients(i);
    check(math::abs(defect) <= R(64) * scalar_traits<R>::epsilon() * R(R(n + 1) / R(2) + R(1)),
          "sum of the coefficients");
    const auto solved = [](const Integers<R>& x, const R& condition) {
        expect<R>(x.gram, x.wanted, R(R(4) * condition));
    };
    solved(Integers<R>(n, 0, 0), n == 8 ? R(160) : R(1000000));
    // Each row scaled by half of the factor of the one before: a quick convergence.
    solved(Integers<R>(n, 0, 1), n == 8 ? R(43000) : R(math::integer_power(R(2), Index(59))));
    // Nearly dependent errors, a factor of 83 (binary32), 89 (binary64) or 267 (wider types) from
    // the limit of the condition, and beyond it.
    const Index near = n == 8 ? p - 20 : p - 33;
    solved(Integers<R>(n, near, 0),
           R((n == 8 ? R(107) : R(270000)) * math::integer_power(R(2), near)));
    check(solve(Integers<R>(n, n == 8 ? p - 8 : p - 20, 0).gram).status == ill_conditioned,
          "errors that are too nearly dependent");
}

template <RealScalar R> void solutions() {
    Matrix<R> one(1, 1);
    one(0, 0) = R(5);
    expect<R>(one, {R(1)});
    expect<R>(two<R>(R(1), R(0), R(3)), {R(3) / R(4), R(1) / R(4)});
    expect<R>(two<R>(R(2), R(1), R(3)), {R(2) / R(3), R(1) / R(3)});
    // Errors 1 and -3: the Gram matrix is singular, the bordered system is not.
    expect<R>(two<R>(R(1), R(-3), R(9)), {R(3) / R(4), R(1) / R(4)});
    // Errors 1 and 2: the affine combination cancels with signed coefficients.
    expect<R>(two<R>(R(1), R(2), R(4)), {R(2), R(-1)});
    // Orthogonal errors: c_m is proportional to 1/G_mm, and H_8 = 761/280.
    Matrix<R> eight(8, 8);
    std::vector<R> wanted;
    for (int m = 1; m <= 8; ++m) {
        eight(m - 1, m - 1) = R(m);
        wanted.push_back(R(280) / R(761 * m));
    }
    expect<R>(eight, wanted);
}

template <RealScalar R> void scaling() {
    const Extrapolation<R> reference = solve(two<R>(R(2), R(1), R(3)));
    const R e = scalar_traits<R>::epsilon(), tiny = e * e;
    // A power of two changes nothing, although the unscaled system would have
    // an eigenvalue ratio of about e^2.
    for (const R& t : {tiny, R(R(1) / tiny)}) {
        const Extrapolation<R> x = solve(two<R>(R(2) * t, t, R(3) * t));
        check(x.status == accepted && x.coefficients(0) == reference.coefficients(0) &&
                  x.coefficients(1) == reference.coefficients(1),
              "scale of the Gram matrix");
    }
    auto lower = two<R>(R(2), R(1), R(3));
    lower(0, 1) = R(100);
    check(solve(lower).coefficients(0) == reference.coefficients(0), "lower triangle");
}

template <RealScalar R> void rejections() {
    const auto status = [](const Matrix<R>& g) -> ExtrapolationStatus {
        const Extrapolation<R> x = solve(g);
        check(x.status == accepted || x.coefficients.size() == 0, "coefficients of a rejection");
        return x.status;
    };
    check(status(Matrix<R>(1, 1)) == nonpositive_scale &&
              status(Matrix<R>(2, 2)) == nonpositive_scale &&
              status(two<R>(R(-1), R(0), R(-1))) == nonpositive_scale,
          "zero Gram matrix");
    const R top = scalar_traits<R>::largest(), infinity = math::adjacent(top, true);
    check(status(two<R>(R(1), infinity, R(1))) == nonfinite, "nonfinite element");
    check(status(two<R>(R(1) / R(4), top, R(1) / R(4))) == nonfinite, "nonfinite after scaling");
    const R e = scalar_traits<R>::epsilon();
    check(status(two<R>(R(1), R(1), R(1))) == ill_conditioned, "duplicate errors");
    check(status(two<R>(R(1), R(1), R(1) + e)) == ill_conditioned, "nearly duplicate errors");

    // One pair: the bordered matrix [[1,1],[1,0]] has the eigenvalue ratio
    // (3 - sqrt(5))/2 = 0.38196..., whatever the element of the Gram matrix.
    Matrix<R> one(1, 1);
    one(0, 0) = R(7);
    const auto limited = [&](const R& conditioning, const R& affine) -> ExtrapolationStatus {
        return extrapolate<R>(one, conditioning, affine).status;
    };
    check(limited(R(19) / R(50), sum_limit<R>()) == accepted, "ratio above the limit");
    check(limited(R(39) / R(100), sum_limit<R>()) == ill_conditioned, "ratio below the limit");
    // Limits that nothing satisfies isolate the two checks of the solution.
    check(limited(spectrum_limit<R>(), R(-1)) == affine_sum, "affine check");
    check(limited(R(-1), sum_limit<R>()) == backward_error, "residual check");
    check(limited(R(-1), R(-1)) == affine_sum, "order of the checks");

    const auto refused = [](Index rows, Index columns) {
        try {
            solve(Matrix<R>(rows, columns));
        } catch (const Error& error) {
            check(error.kind() == ErrorKind::internal_error, "kind of a shape error");
            return;
        }
        throw std::runtime_error("shape accepted");
    };
    refused(0, 0);
    refused(largest<R> + 1, largest<R> + 1);
    refused(2, 1);
}

template <RealScalar R> void run() {
    solutions<R>();
    largest_order<R>();
    scaling<R>();
    rejections<R>();
}
} // namespace

int main(int argc, char**) {
    try {
        establish_numerical_context({.mpfr_precision_bits = argc > 1 ? 512 : 256});
        linalg::set_backend_threads(1);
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

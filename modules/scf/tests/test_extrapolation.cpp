// The bordered system of DII-EQ-002 for a given Gram matrix
// (mahoqc/scf/extrapolation.hpp). The expected coefficients are the minimizers
// of c^T G c with unit sum, worked out by hand.
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/scf/extrapolation.hpp"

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

// The bordered matrices below have condition numbers under 200; the bound is
// a rounding bound for a system of order at most nine with that factor.
template <RealScalar R> void expect(const Matrix<R>& gram, const std::vector<R>& wanted) {
    const Extrapolation<R> x = solve(gram);
    check(x.status == accepted && x.coefficients.size() == std::ssize(wanted), "not accepted");
    for (Index i = 0; i < x.coefficients.size(); ++i)
        check(math::abs(R(x.coefficients(i) - wanted[static_cast<std::size_t>(i)])) <=
                  R(2048) * scalar_traits<R>::epsilon(),
              "coefficient");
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
    refused(9, 9);
    refused(2, 1);
}

template <RealScalar R> void run() {
    solutions<R>();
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

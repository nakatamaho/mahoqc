// The rounding error of one residual, against the next wider type. It prints
// numbers for docs/verification/cc.md and judges nothing; it is not a test.
#include "problem.hpp"

#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/cc/residual.hpp"

#include <iomanip>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;

// Every number of Low is a number of High, so both types get the same data.
template <typename High, typename Low> High wider(const Low& x) {
    if constexpr (scalar_traits<Low>::is_complex) {
        using Real = typename scalar_traits<High>::real_type;
        return {math::convert<Real>(x.real()), math::convert<Real>(x.imag())};
    } else {
        return math::convert<High>(x);
    }
}
template <typename High, typename Low> linalg::Matrix<High> wider(const linalg::Matrix<Low>& m) {
    linalg::Matrix<High> r(m.rows(), m.columns());
    for (Index j = 0; j < m.columns(); ++j) {
        for (Index i = 0; i < m.rows(); ++i) {
            r(i, j) = wider<High>(m(i, j));
        }
    }
    return r;
}
template <typename High, typename Low> Amplitudes<High> wider(const Amplitudes<Low>& t) {
    Amplitudes<High> r(t.counts(alpha), t.counts(beta));
    for (const Spin s : {alpha, beta}) {
        r.singles(s) = wider<High>(t.singles(s));
    }
    for (const auto& [s, u] :
         {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
        for (Index k = 0; k < t.doubles(s, u).size(); ++k) {
            r.doubles(s, u).data()[k] = wider<High>(t.doubles(s, u).data()[k]);
        }
    }
    return r;
}

// The integer data made noninteger and of ordinary sizes: integrals and matrices
// about one, amplitudes about 1/10.
template <typename Low> Problem<Low> data(Index n, Index oa, Index ob) {
    Problem<Low> p = integer_problem<Low>(n, {{{oa, n - oa}, {ob, n - ob}}}, {0, 0}, 100, 1);
    const Low scale = Low(1) / Low(7);
    for (Index k = 0; k < p.w.size(); ++k) {
        p.w.data()[k] *= scale;
    }
    for (Index k = 0; k < n * n; ++k) {
        p.h.data()[k] *= scale;
    }
    const Low amplitude = Low(1) / Low(13), column = Low(5) / Low(7);
    for (auto& c : p.orbitals.c) {
        for (Index k = 0; k < n * n; ++k) {
            c.data()[k] *= column;
        }
    }
    for (const Spin s : {alpha, beta}) {
        for (Index k = 0; k < p.t.singles(s).rows() * p.t.singles(s).columns(); ++k) {
            p.t.singles(s).data()[k] *= amplitude;
        }
        for (Index k = 0; k < p.t.doubles(s, s).size(); ++k) {
            p.t.doubles(s, s).data()[k] *= amplitude;
        }
    }
    for (Index k = 0; k < p.t.doubles(alpha, beta).size(); ++k) {
        p.t.doubles(alpha, beta).data()[k] *= amplitude;
    }
    return p;
}

template <typename Low, typename High> void measure(Index n, Index oa, Index ob) {
    const auto p = data<Low>(n, oa, ob);
    linalg::Tensor4<High> w(n, n, n, n);
    for (Index k = 0; k < w.size(); ++k) {
        w.data()[k] = wider<High>(p.w.data()[k]);
    }
    const Problem<High> q{wider<High>(p.h),
                          std::move(w),
                          {{wider<High>(p.orbitals.c[0]), wider<High>(p.orbitals.c[1])},
                           p.orbitals.occupied,
                           p.orbitals.frozen},
                          wider<High>(p.t),
                          {}};
    const auto evaluate = [](const auto& problem) {
        using Scalar = std::remove_cvref_t<decltype(problem.h(0, 0))>;
        if constexpr (scalar_traits<Scalar>::is_complex) {
            const DenseBackend<Scalar> backend(problem.h.view(), problem.w);
            return residual(problem.space(backend), backend, problem.t);
        } else {
            const AoBackend<Scalar> backend(problem.h.view(), problem.eri());
            return residual(problem.space(backend), backend, problem.t);
        }
    };
    const auto low = evaluate(p);
    const auto high = evaluate(q);
    Real64 error = 0, size = 0;
    compare(wider<High>(low.omega), high.omega, [&](const char*, const High& x, const High& y) {
        error = std::max(error, size_of(High(x - y)));
        size = std::max(size, size_of(y));
    });
    const Real64 e = size_of(wider<High>(Low(scalar_traits<Low>::epsilon())));
    const Real64 energy = size_of(high.energy.total());
    const Real64 off = size_of(High(wider<High>(low.energy.total()) - high.energy.total()));
    std::cout << scalar_traits<Low>::name << (scalar_traits<Low>::is_complex ? " complex" : "")
              << " n=" << n << " o=" << oa << ',' << ob << std::setprecision(3)
              << "  omega: largest " << size << " error " << error << " = " << error / (e * size)
              << " e  energy: " << energy << " error " << off << " = " << off / (e * energy)
              << " e\n";
}
template <typename Low, typename High> void sizes() {
    if constexpr (scalar_traits<Low>::is_complex) {
        measure<Low, High>(4, 2, 1);
        measure<Low, High>(6, 3, 2);
    } else {
        measure<Low, High>(4, 2, 1);
        measure<Low, High>(8, 3, 2);
        measure<Low, High>(12, 5, 4);
        measure<Low, High>(16, 5, 5);
    }
}
} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        sizes<Binary32, Binary64>();
        sizes<ComplexBinary32, ComplexBinary64>();
#if defined(MAHOQC_ENABLE_MPFR)
        sizes<Binary64, MultiPrecision>();
#endif
#if defined(MAHOQC_ENABLE_BINARY128) && defined(MAHOQC_ENABLE_MPFR)
        sizes<Binary128, MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

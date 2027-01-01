#pragma once
#include "interval.hpp"
#include "mahoqc/gausslet/gram.hpp"

#include <cstddef>
#include <vector>

// Even sequences are stored for n >= 0 here.
namespace mahoqc::gausslet::detail {
#if defined(MAHOQC_ENABLE_MPFR)

template <RealScalar Real> Interval<Real> exponential(const Interval<Real>& x) {
    Interval<Real> z;
    mpfr_exp(z.lo.get_mpfr_t(), x.lo.get_mpfr_t(), MPFR_RNDD);
    mpfr_exp(z.hi.get_mpfr_t(), x.hi.get_mpfr_t(), MPFR_RNDU);
    return z;
}

template <RealScalar Real> Interval<Real> integer(Index n) {
    return Interval<Real>(math::from_integer<Real>(n));
}

template <RealScalar Real> Upper<Real> upper(Index n) {
    return Upper<Real>(math::from_integer<Real>(n));
}

// At most 2k 2^-W, an upper bound of k 2^-W/(1-k 2^-W).
template <RealScalar Real> Upper<Real> chain(Index k) {
    const Real cost = math::from_integer<Real>(k) * scalar_traits<Real>::epsilon();
    require(cost < Real(1) / 2, "Vacuous rounding count");
    return Upper<Real>(cost);
}

template <RealScalar Real> void accumulate(Real& sum, const Real& x, const Real& y) {
    mpfr_fma(sum.get_mpfr_t(), x.get_mpfr_t(), y.get_mpfr_t(), sum.get_mpfr_t(), MPFR_RNDN);
}

// Sum over both signs of (1+stride |n|)^m |x_n| for m = 0 ... order.
template <RealScalar Real>
std::vector<Upper<Real>> norms(const std::vector<Real>& half, int order, Index stride = 1) {
    std::vector<Upper<Real>> result(static_cast<std::size_t>(order) + 1);
    for (std::size_t n = 0; n < half.size(); ++n) {
        const Upper<Real> weight = upper<Real>(1 + stride * static_cast<Index>(n));
        Upper<Real> term(half[n]);
        if (n)
            term = term + term;
        for (Upper<Real>& sum : result) {
            sum = sum + term;
            term = term * weight;
        }
    }
    return result;
}

// Fine Gram sequence with radii and weighted norms of everything omitted.
// Terms below the cutoff are dropped, never without their charge.
template <RealScalar Real> struct FineGram {
    std::vector<Real> values;
    std::vector<Upper<Real>> norm, error, tail;
};

template <RealScalar Real>
FineGram<Real> fine_gram(WidthRatio width, int order, const Real& cutoff) {
    using I = Interval<Real>;
    const I denominator = integer<Real>(width.denominator).square();
    const I scale = denominator.divided(integer<Real>(2 * Index(width.numerator)).square());
    FineGram<Real> gram;
    std::vector<Real> radii;
    for (Index n = 0;; ++n) {
        require(n <= 4096, "Fine Gram range");
        const I value = exponential(-(integer<Real>(n * n) * scale));
        const I weight = integer<Real>(n + 1);
        const I growth = integer<Real>(n + 2).divided(weight);
        I ratio = exponential(-(integer<Real>(2 * n + 1) * scale)), term = value;
        for (int m = 0; m < order; ++m) {
            ratio = ratio * growth;
            term = term * weight;
        }
        if (n > 0 && ratio.hi < Real(1) / 2 && term.hi < cutoff) {
            // GLT-EQ-101: ratios fall with n for every weight up to the order.
            I first = value + value;
            for (int m = 0; m <= order; ++m) {
                gram.tail.emplace_back(first.divided(integer<Real>(1) - ratio).hi);
                first = first * weight;
            }
            break;
        }
        gram.values.push_back(value.center());
        const I error = value - I(gram.values.back());
        radii.push_back(std::max(Real(-error.lo), error.hi));
    }
    gram.norm = norms(gram.values, order);
    gram.error = norms(radii, order);
    return gram;
}

// GLT-EQ-101 for a destination of `bits` significand bits, unweighted.
template <RealScalar Real> FineTable enclose_fine(WidthRatio width, int bits) {
    const auto quotient = [&](Index n) -> Interval<Real> { // n d^2/(4 rho^2) from exact integers
        return integer<Real>(n * Index(width.denominator) * width.denominator)
            .divided(integer<Real>(4 * Index(width.numerator) * width.numerator));
    };
    FineTable table;
    table.width = width;
    table.precision = bits;
    const Real cutoff = scale(Real(1), 2 * (1 - Index(bits)));
    for (Index n = 0;; ++n) {
        require(n <= 4096, "Fine Gram range");
        const Interval<Real> value = exponential(-quotient(n * n));
        const Interval<Real> ratio = exponential(-quotient(2 * n + 1));
        if (n > 0 && ratio.hi < Real(1) / 2 && value.hi < cutoff) {
            // Successive ratios fall with n; the same bound holds on both sides.
            const Interval<Real> tail = (value + value).divided(integer<Real>(1) - ratio);
            table.omitted = exact_dyadic(value.hi);
            table.tail = exact_dyadic(tail.hi);
            table.cutoff = n;
            return table;
        }
        table.lower.push_back(exact_dyadic(value.lo));
        table.upper.push_back(exact_dyadic(value.hi));
    }
}

// GLT-EQ-002: weighted residual of an even candidate, for every weight. The
// caller rejects a residual of one or more and a nonpositive mass.
template <RealScalar Real> struct Certificate {
    std::vector<Upper<Real>> norm;
    std::vector<Upper<Real>> cost; // rounding, radii and omitted terms of the Gram norm
    std::vector<Real> residual;
    Real mass;
    Index products = 0;
};

// Norm error of the correction by (1-r)^(-1/2). No bound exists from one on.
template <RealScalar Real> Real correction(const Upper<Real>& norm, const Real& u) {
    require(u < 1, "Residual norm at least one");
    const Interval<Real> one(Real(1)), root = (one - Interval<Real>(u)).radical();
    return (Interval<Real>(norm.v) * Interval<Real>(u)).divided(root * (one + root)).hi;
}

template <RealScalar Real>
Certificate<Real> certify(const std::vector<Real>& q, const FineGram<Real>& gram, int order) {
    const Index radius = size(q.size()) - 1, reach = size(gram.values.size()) - 1;
    const auto at = [](const std::vector<Real>& x, Index n) -> const Real& {
        return x[static_cast<std::size_t>(n < 0 ? -n : n)];
    };
    Certificate<Real> result;
    result.norm = norms(q, order);
    // Linear autocorrelation, no wrap. The terms i and lag-i agree.
    std::vector<Real> square;
    for (Index lag = 0; lag <= 2 * radius; ++lag) {
        Real sum(0);
        const Index count = 2 * radius + 1 - lag;
        for (Index i = radius; i > radius - count / 2; --i)
            accumulate(sum, at(q, i), at(q, i - lag));
        sum *= 2;
        if (count % 2)
            accumulate(sum, at(q, radius - count / 2), at(q, radius - count / 2 - lag));
        square.push_back(sum);
        result.products += (count + 1) / 2;
    }
    std::vector<Real> defect;
    for (Index lag = 0; lag <= 2 * radius + reach; ++lag) {
        Real sum(0);
        const Index last = std::min(reach, lag + 2 * radius);
        for (Index i = std::max(-reach, lag - 2 * radius); i <= last; ++i) {
            accumulate(sum, at(gram.values, i), at(square, lag - i));
            ++result.products;
        }
        defect.push_back(lag ? Real(-sum) : Real(1 - sum));
    }
    const auto measured = norms(defect, order);
    const Upper<Real> rounding = chain<Real>(radius + 2 * reach + 8);
    Interval<Real> mass;
    for (Index n = radius; n > 0; --n)
        mass = mass + Interval<Real>(at(q, n));
    mass = mass + mass + Interval<Real>(at(q, 0));
    result.mass = mass.lo;
    for (std::size_t m = 0; m < measured.size(); ++m) {
        result.cost.push_back(rounding * gram.norm[m] + gram.error[m] + gram.tail[m]);
        const Upper<Real> u = measured[m] + result.norm[m] * result.norm[m] * result.cost[m] +
                              Upper<Real>(scalar_traits<Real>::epsilon());
        result.residual.push_back(u.v);
    }
    return result;
}
#endif
} // namespace mahoqc::gausslet::detail

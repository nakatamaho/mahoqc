#pragma once
#include "mahoqc/gausslet/gram.hpp"

namespace mahoqc::gausslet {

// Evaluator infrastructure, docs/design/gausslet.md, "Evaluator".

// A computed number and an upper bound of its distance from the exact one. Each
// operation adds the exact error of its own rounding, not a multiple of the
// result; the bound arithmetic is inflated as in item 6 of the error model.
template <RealScalar Real> struct Ball {
    Real value = Real(0), radius = Real(0);

    Ball() = default;
    explicit Ball(Real x, Real r = Real(0)) : value(std::move(x)), radius(std::move(r)) {}
    explicit Ball(const Stored<Real>& x) : value(x.value), radius(x.error) {}

    static Ball integer(Index n) {
        const Index precision = Index(scalar_traits<Real>::precision());
        const Index limit = Index(1) << std::min(precision, Index(62));
        if (n <= -limit || n >= limit)
            throw Error(ErrorKind::unsupported, "Inexact integer");
        return Ball(math::from_integer<Real>(n));
    }
    static Ball pi() {
        const Real x = math::pi<Real>();
        return Ball(x, Real(x * scalar_traits<Real>::epsilon())); // two half units, x < 4
    }

    Real upper() const { return detail::outward(Real(math::abs(value) + radius), 1); }

    Ball operator-() const { return Ball(Real(-value), radius); }

    friend Ball operator+(const Ball& x, const Ball& y) {
        const Real z = x.value + y.value, part = z - x.value;
        const Real left = x.value - Real(z - part), right = y.value - part;
        const Real error = math::abs(Real(left + right)); // exact without overflow
        return Ball(z, bound(Real(x.radius + y.radius), error, false));
    }
    friend Ball operator-(const Ball& x, const Ball& y) { return x + -y; }

    // x y + z of exact numbers whose sum is a rounding residual of z.
    static Ball residual(const Real& x, const Real& y, const Real& z) {
        if (x == 0 || y == 0)
            return Ball(z);
        const Real rest = math::fma(x, y, z);
        if (rest == 0 && !tiny(z)) // no digit can lie below the least normal number
            return Ball(rest);
        const Real unit = scalar_traits<Real>::epsilon() / 2;
        return Ball(rest, detail::outward(Real(math::abs(rest) * unit +
                                               2 * scalar_traits<Real>::smallest_normal()),
                                          3));
    }

    friend Ball operator*(const Ball& x, const Ball& y) {
        const Real z = x.value * y.value;
        const Real rest = math::fma(x.value, y.value, Real(-z));
        bool lost = z == 0 ? x.value != 0 && y.value != 0 : tiny(z);
        Real inherited(0);
        if (y.radius != 0)
            inherited = math::abs(Real(x.value * y.radius)) + math::abs(Real(x.radius * y.radius));
        if (x.radius != 0)
            inherited += math::abs(Real(y.value * x.radius));
        // Underflow of these products is covered by `bound` unless all vanish.
        lost = lost || (inherited == 0 && (x.radius != 0 || y.radius != 0));
        return Ball(z, bound(inherited, math::abs(rest), lost));
    }

    friend Ball operator/(const Ball& x, const Ball& y) {
        const Real room = math::abs(y.value) - y.radius;
        if (!(room > 0))
            throw Error(ErrorKind::numerical_failure, "Divisor contains zero");
        const Real z = x.value / y.value;
        const Real rest = math::abs(math::fma(z, y.value, Real(-x.value)));
        const Real product = math::abs(z) * y.radius;
        const bool lost = (x.value != 0 && (tiny(z) || tiny(x.value))) ||
                          (product == 0 && z != 0 && y.radius != 0);
        // |x'/y' - z| <= (|x' - z y| + |z| |y' - y|)/|y'|. Residual, product and
        // quotient lose at most a least normal number each, the first two
        // before the division.
        Real error = rest + x.radius + product;
        if (error != 0 || lost)
            error = error / room +
                    3 * scalar_traits<Real>::smallest_normal() / math::min(room, Real(1));
        return Ball(z, bound(error, Real(0), false));
    }

    // Also |sqrt(x') - sqrt(x)| <= sqrt|x' - x| near zero.
    friend Ball root(const Ball& x) {
        if (x.value < -x.radius)
            throw Error(ErrorKind::numerical_failure, "Root of a negative number");
        if (!(x.value > 4 * x.radius))
            return Ball(
                Real(0),
                detail::outward(math::sqrt(detail::outward(Real(math::abs(x.value) + x.radius), 1)),
                                1));
        const Real z = math::sqrt(x.value);
        const Real rest = math::abs(math::fma(z, z, Real(-x.value)));
        // |sqrt(x') - z| <= (|x' - x| + |x - z^2|)/z. A small z magnifies a lost
        // residual; a large one can bring the whole quotient below the range.
        Real error = Real(x.radius + rest) / z;
        if (x.radius != 0 || rest != 0 || tiny(x.value))
            error += 4 * scalar_traits<Real>::smallest_normal() / math::min(z, Real(1));
        return Ball(z, bound(error, Real(0), false));
    }

    friend Ball absolute(const Ball& x) { return Ball(math::abs(x.value), x.radius); }

  private:
    // Residuals of results this small may themselves underflow.
    static bool tiny(const Real& z) {
        const Real eps = scalar_traits<Real>::epsilon();
        if (math::abs(z) >= eps) // far above the last line in every type
            return false;
        return math::abs(z) * eps * eps < 4 * scalar_traits<Real>::smallest_normal();
    }
    static Real bound(const Real& inherited, const Real& error, bool lost) {
        Real sum = inherited + error;
        if (lost)
            sum += 4 * scalar_traits<Real>::smallest_normal();
        if (!math::is_finite(sum))
            throw Error(ErrorKind::numerical_failure, "Error bound range");
        if (sum == 0)
            return sum;
        // As detail::outward for at most ten roundings; the added least normal
        // number also covers underflow of the radius products.
        const Real relative = 16 * scalar_traits<Real>::epsilon();
        return sum + Real(sum * relative + scalar_traits<Real>::smallest_normal());
    }
};

template <RealScalar Real> Ball<Real> widen(const Ball<Real>& x, const Real& error) {
    return error == 0 ? x : Ball<Real>(x.value, detail::outward(Real(x.radius + error), 1));
}

namespace detail {

// Fixed order, pairwise. The leaf returns a ball; an empty sum is exact zero.
template <RealScalar Real, class Leaf>
Ball<Real> total(Index first, Index count, const Leaf& leaf) {
    if (count <= 0)
        return Ball<Real>();
    if (count == 1)
        return leaf(first);
    const Index half = count / 2;
    return total<Real>(first, half, leaf) + total<Real>(first + half, count - half, leaf);
}

template <RealScalar Real> Ball<Real> power(const Ball<Real>& x, int n) {
    Ball<Real> result(Real(1));
    for (; n > 0; --n)
        result = result * x;
    return result;
}

// Halves x until |x| <= 2^-(g/2+1), with g about the square root of half the
// precision, at most 8, and returns the number of halvings. Each one saves
// series terms. Undoing it squares a phase, which doubles its absolute bound;
// the exponential keeps the relative bound of exp(x) - 1 instead.
template <RealScalar Real> int halvings(Real& x) {
    int guard = 1, count = 0;
    while (guard < 8 && Index(2) * guard * guard < Index(scalar_traits<Real>::precision()))
        ++guard;
    const Real limit = scale(Real(1), -Index(guard) / 2 - 1);
    for (; math::abs(x) > limit; ++count) {
        if (count > 64)
            throw Error(ErrorKind::numerical_failure, "Elementary argument range");
        x /= 2;
    }
    return count;
}

} // namespace detail

// Taylor series of E = exp(t) - 1 after exact halvings. E (2 + E) undoes one
// halving; from |E| > 1/4 on S = 1 + E is squared instead. No library function,
// so no documented accuracy of one is needed.
template <RealScalar Real> Ball<Real> exponential(const Ball<Real>& x) {
    const Real eps = scalar_traits<Real>::epsilon();
    const Index precision = Index(scalar_traits<Real>::precision());
    if (Real(-x.value - x.radius) > math::from_integer<Real>(2 * precision))
        return Ball<Real>(Real(0), Real(eps * eps)); // exp(-2p) < 2^(-2p)
    if (!(x.radius <= 1))
        throw Error(ErrorKind::numerical_failure, "Exponential argument uncertainty");
    Real t = x.value;
    const int count = detail::halvings(t);
    const Ball<Real> step(t), one(Real(1)), two(Real(2));
    // Relative to E, but far enough above underflow to end for every t.
    const Real negligible = std::max(Real(math::abs(t) * eps / 16), Real(eps * eps));
    Ball<Real> term = one, sum;
    for (int n = 1;; ++n) {
        term = term * step / Ball<Real>::integer(n);
        // The ratio of later terms stays below one half.
        if (term.upper() < negligible) {
            sum = widen(sum, Real(2 * term.upper()));
            break;
        }
        sum = sum + term;
    }
    bool whole = false; // whether the one is already in the sum
    for (int k = 0; k < count; ++k) {
        if (!whole && math::abs(sum.value) > Real(1) / 4) {
            sum = one + sum;
            whole = true;
        }
        sum = whole ? sum * sum : sum * (two + sum);
    }
    if (!whole)
        sum = one + sum;
    if (x.radius == 0)
        return sum;
    // |exp(r) - 1| <= r + r^2 for 0 <= r <= 1.
    return widen(sum, detail::outward(Real(sum.upper() * (x.radius + x.radius * x.radius) +
                                           2 * scalar_traits<Real>::smallest_normal()),
                                      4));
}

// cos and sin of one angle in radians.
template <RealScalar Real> struct Phase {
    Ball<Real> c = Ball<Real>(Real(1)), s;

    friend Phase operator*(const Phase& x, const Phase& y) {
        return {x.c * y.c - x.s * y.s, x.c * y.s + x.s * y.c};
    }
};

template <RealScalar Real> Phase<Real> phase(const Ball<Real>& x) {
    const Real eps = scalar_traits<Real>::epsilon();
    Real t = x.value;
    const int count = detail::halvings(t);
    const Ball<Real> step(t);
    Phase<Real> sum;
    Ball<Real> term(Real(1));
    for (int n = 1;; ++n) {
        term = term * step / Ball<Real>::integer(n);
        if (term.upper() < eps / 16) {
            sum.c = widen(sum.c, Real(2 * term.upper()));
            sum.s = widen(sum.s, Real(2 * term.upper()));
            break;
        }
        Ball<Real>& part = n % 2 ? sum.s : sum.c;
        part = n % 4 > 1 ? part - term : part + term;
    }
    for (int k = 0; k < count; ++k)
        sum = sum * sum;
    return {widen(sum.c, x.radius), widen(sum.s, x.radius)};
}

// Phases of n times one angle for 0 <= n <= last; logarithmic product depth.
template <RealScalar Real> std::vector<Phase<Real>> phases(const Ball<Real>& x, Index last) {
    std::vector<Phase<Real>> result(static_cast<std::size_t>(last) + 1);
    if (last > 0)
        result[1] = phase(x);
    for (std::size_t n = 2; n < result.size(); ++n)
        result[n] = result[n / 2] * result[n - n / 2];
    return result;
}

} // namespace mahoqc::gausslet

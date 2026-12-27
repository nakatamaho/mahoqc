#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_TWOFOLD_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_TWOFOLD_HPP

// Guard digits in every build: a number as the unevaluated sum of two numbers of a real type,
// with about twice its precision. The errors of a sum and of a product of two numbers of the
// type are found exactly, the latter by one fused operation.

#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"

namespace mahoqc::response_gradient::test {

template <RealScalar R> struct Twofold {
    R high{}, low{};

    Twofold() = default;
    Twofold(const R& x) : high(x) {}
    explicit Twofold(int x) : high(x) {}
    Twofold(const R& a, const R& b) : high(a), low(b) {}

    R rounded() const { return high + low; }

    // The exact sum of any two numbers.
    static Twofold sum(const R& a, const R& b) {
        const R s = a + b;
        const R other = s - a;
        const R first = a - (s - other), second = b - other;
        return {s, R(first + second)};
    }
    static Twofold product(const R& a, const R& b) {
        const R p = a * b;
        return {p, math::fma(a, b, R(-p))};
    }

    friend Twofold operator+(const Twofold& x, const Twofold& y) {
        const Twofold s = sum(x.high, y.high), t = sum(x.low, y.low);
        const Twofold u = sum(s.high, R(s.low + t.high));
        return sum(u.high, R(u.low + t.low));
    }
    friend Twofold operator-(const Twofold& x) { return {R(-x.high), R(-x.low)}; }
    friend Twofold operator-(const Twofold& x, const Twofold& y) { return x + (-y); }
    friend Twofold operator*(const Twofold& x, const Twofold& y) {
        const Twofold p = product(x.high, y.high);
        const R cross = x.high * y.low + x.low * y.high;
        return sum(p.high, R(p.low + cross));
    }
    friend Twofold operator/(const Twofold& x, const Twofold& y) {
        const R first = x.high / y.high;
        const Twofold rest = x - y * Twofold(first);
        const R second = rest.high / y.high;
        const Twofold last = rest - y * Twofold(second);
        return sum(first, second) + Twofold(R(last.high / y.high));
    }
    Twofold& operator+=(const Twofold& x) { return *this = *this + x; }
    Twofold& operator-=(const Twofold& x) { return *this = *this - x; }
    friend bool operator<(const Twofold& x, const Twofold& y) {
        return x.high < y.high || (x.high == y.high && x.low < y.low);
    }
    friend Twofold magnitude(const Twofold& x) { return x < Twofold(0) ? -x : x; }
};

} // namespace mahoqc::response_gradient::test

#endif

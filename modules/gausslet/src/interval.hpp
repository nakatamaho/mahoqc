#pragma once
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/scalar.hpp"

#include <algorithm>
#include <utility>

namespace mahoqc::gausslet::detail {
#if defined(MAHOQC_ENABLE_MPFR)
inline void require(bool ok, const char* message) {
    if (!ok)
        throw Error(ErrorKind::numerical_failure, message);
}

// Directed operations on the MPFR work scalar. No change to the process
// rounding mode. Denominators and radicals below are nonnegative.
template <RealScalar Real> struct Interval {
    Real lo, hi;
    Interval() : lo(0), hi(0) {}
    explicit Interval(const Real& x) : lo(x), hi(x) {}
    Interval(Real a, Real b) : lo(std::move(a)), hi(std::move(b)) {}
    Real center() const { return (lo + hi) / 2; }
    friend Interval operator-(const Interval& a) { return {Real(-a.hi), Real(-a.lo)}; }
    friend Interval operator+(const Interval& a, const Interval& b) {
        Interval z;
        mpfr_add(z.lo.get_mpfr_t(), a.lo.get_mpfr_t(), b.lo.get_mpfr_t(), MPFR_RNDD);
        mpfr_add(z.hi.get_mpfr_t(), a.hi.get_mpfr_t(), b.hi.get_mpfr_t(), MPFR_RNDU);
        return z;
    }
    friend Interval operator-(const Interval& a, const Interval& b) { return a + (-b); }
    friend Interval operator*(const Interval& a, const Interval& b) {
        Interval z;
        const auto product = [](Real& out, const Real& x, const Real& y, mpfr_rnd_t mode) {
            mpfr_mul(out.get_mpfr_t(), x.get_mpfr_t(), y.get_mpfr_t(), mode);
        };
        if (a.lo >= 0) {
            product(z.lo, b.lo < 0 ? a.hi : a.lo, b.lo, MPFR_RNDD);
            product(z.hi, b.hi < 0 ? a.lo : a.hi, b.hi, MPFR_RNDU);
        } else if (a.hi <= 0) {
            product(z.lo, b.hi < 0 ? a.hi : a.lo, b.hi, MPFR_RNDD);
            product(z.hi, b.lo < 0 ? a.lo : a.hi, b.lo, MPFR_RNDU);
        } else if (b.lo >= 0 || b.hi <= 0) {
            return b * a;
        } else {
            Real t;
            product(z.lo, a.lo, b.hi, MPFR_RNDD);
            product(t, a.hi, b.lo, MPFR_RNDD);
            z.lo = std::min(t, z.lo);
            product(z.hi, a.hi, b.hi, MPFR_RNDU);
            product(t, a.lo, b.lo, MPFR_RNDU);
            z.hi = std::max(t, z.hi);
        }
        return z;
    }
    Interval divided(const Interval& b) const {
        require(b.lo > 0, "Unresolved denominator");
        Interval z;
        mpfr_div(z.lo.get_mpfr_t(), lo.get_mpfr_t(), (lo < 0 ? b.lo : b.hi).get_mpfr_t(),
                 MPFR_RNDD);
        mpfr_div(z.hi.get_mpfr_t(), hi.get_mpfr_t(), (hi < 0 ? b.hi : b.lo).get_mpfr_t(),
                 MPFR_RNDU);
        return z;
    }
    Interval radical() const {
        require(lo >= 0, "Invalid radical");
        Interval z;
        mpfr_sqrt(z.lo.get_mpfr_t(), lo.get_mpfr_t(), MPFR_RNDD);
        mpfr_sqrt(z.hi.get_mpfr_t(), hi.get_mpfr_t(), MPFR_RNDU);
        return z;
    }
    Interval square() const {
        Interval z = *this * *this;
        if (lo <= 0 && hi >= 0)
            z.lo = 0;
        return z;
    }
};

// Upper bound of a nonnegative quantity. Every operation rounds upward.
template <RealScalar Real> struct Upper {
    Real v;
    Upper() : v(0) {}
    explicit Upper(const Real& x) : v(math::abs(x)) {}
    friend Upper operator+(const Upper& a, const Upper& b) {
        Upper z;
        mpfr_add(z.v.get_mpfr_t(), a.v.get_mpfr_t(), b.v.get_mpfr_t(), MPFR_RNDU);
        return z;
    }
    friend Upper operator*(const Upper& a, const Upper& b) {
        Upper z;
        mpfr_mul(z.v.get_mpfr_t(), a.v.get_mpfr_t(), b.v.get_mpfr_t(), MPFR_RNDU);
        return z;
    }
};
#endif
} // namespace mahoqc::gausslet::detail

#pragma once
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"

#include <algorithm>

// Sum of products that keeps the rounding errors of its operations, exactly but for underflow
// and overflow, with a bound of its own error, docs/design/gausslet-rhf.md#compensated. For
// numbers that decide something: the norm of a residual and the defect of orthonormality.

namespace mahoqc::gausslet_scf::detail {

template <RealScalar Real> class CompensatedSum {
  public:
    // The bound is derived for n eps <= 1/16, eps the unit roundoff.
    static void check(Index terms) {
        const Index bits = std::min(Index(scalar_traits<Real>::precision()) - 4, Index(60));
        if (terms < 0 || terms > Index(1) << bits)
            throw Error(ErrorKind::unsupported, "Too many terms for a compensated sum");
    }

    // For at most so many products after the start value, which is exact.
    explicit CompensatedSum(Index terms, const Real& start = Real(0))
        : terms_(terms), high_(start), low_(0), size_(math::abs(start)) {
        check(terms);
    }

    void add(const Real& x, const Real& y) {
        const Real product = x * y;
        const Real lost = math::fma(x, y, Real(-product));
        const Real sum = high_ + product;
        const Real part = sum - high_;
        const Real rest = Real(high_ - Real(sum - part)) + Real(product - part);
        high_ = sum;
        low_ += Real(rest + lost);
        size_ += math::abs(product);
    }

    Real value() const { return high_ + low_; }

    // Upper value of |value() - exact sum|. Not finite if the sum left the range.
    Real error() const {
        const Real unit = scalar_traits<Real>::epsilon() / 2;
        const Real q = math::from_integer<Real>(terms_ + 1) * unit;
        const Real lost =
            8 * math::from_integer<Real>(terms_) * scalar_traits<Real>::smallest_normal();
        return 2 * unit * math::abs(value()) + 2 * q * q * size_ + lost;
    }

  private:
    Index terms_;
    Real high_, low_; // the plain sum, and the sum of the errors
    Real size_;       // of the magnitudes
};

} // namespace mahoqc::gausslet_scf::detail

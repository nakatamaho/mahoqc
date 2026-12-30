#ifndef MAHOQC_CC_SRC_TRIPLES_HPP
#define MAHOQC_CC_SRC_TRIPLES_HPP

// The steps of solve_with_triples() that concern the triples, the evaluation for every
// scalar type, and the sum that keeps its range. Private to cc and its tests. See
// docs/design/cc.md, "Triples" and "Residual".

#include "kernel.hpp"

#include "mahoqc/cc/reference.hpp"
#include "mahoqc/cc/triples.hpp"

#include <array>
#include <functional>
#include <span>

namespace mahoqc::cc::detail {

// A number is m B^e with 1/h <= |m| <= h, B = h^2 a power of two. The product of two
// such m divided by a third is a normal number: h^3 is below the largest number and
// 1/h^3 above the smallest normal one. The steps with B are exact.
template <RealScalar Real> class Ranges {
  public:
    Ranges() {
        const Real largest = scalar_traits<Real>::largest();
        high_ = Real(2);
        base_ = high_ * high_;
        while (base_ < Real(largest / base_)) {
            high_ = base_;
            base_ = high_ * high_;
        }
        low_ = Real(1) / high_;
    }
    const Real& base() const { return base_; }
    const Real& low() const { return low_; }
    // Makes m the m of a finite nonzero number m B^e and corrects e.
    void split(Real& m, Index& e) const {
        for (; math::abs(m) > high_; ++e) {
            m = Real(m / base_);
        }
        for (; math::abs(m) < low_; --e) {
            m = Real(m * base_);
        }
    }
    // m B^e in the type: not finite above its range.
    Real join(Real m, Index e) const {
        for (; e > 0; --e) {
            m = Real(m * base_);
        }
        for (; e < 0; ++e) {
            m = Real(m / base_);
        }
        return m;
    }

  private:
    Real high_, base_, low_;
};

// The compensated sum of x y / d in the order of the calls. Its exponent is carried
// beside it, which is the range rule of docs/design/cc.md, "Residual": no term is lost
// unless it is negligible against the largest one. The numbers are finite and d is not zero.
template <RealScalar Real> class RangeSum {
  public:
    explicit RangeSum(const Ranges<Real>& ranges) : ranges_(&ranges) {}

    void add(Real x, Real y, Real d) {
        if (x == Real(0) || y == Real(0)) {
            return;
        }
        Index e = 0, below = 0;
        ranges_->split(x, e);
        ranges_->split(y, e);
        ranges_->split(d, below);
        Real term = Real(Real(x * y) / d);
        e -= below;
        ranges_->split(term, e);
        add_split(term, e);
    }
    // Adds term B^e, not zero, that split() has made.
    void add_split(Real term, Index e) {
        // After a cancellation the exponent follows the sum down.
        for (; small(sum_.value) && small(sum_.correction) && exponent_ > e; --exponent_) {
            sum_.value = Real(sum_.value * ranges_->base());
            sum_.correction = Real(sum_.correction * ranges_->base());
        }
        for (; exponent_ < e; ++exponent_) {
            sum_.value = Real(sum_.value / ranges_->base());
            sum_.correction = Real(sum_.correction / ranges_->base());
        }
        for (; e < exponent_ && term != Real(0); ++e) {
            term = Real(term / ranges_->base());
        }
        sum_.add(term);
    }
    // The sum is scaled_value() B^exponent().
    const Real& scaled_value() const { return sum_.value; }
    Index exponent() const { return exponent_; }
    // Not finite if the sum exceeds the range of the type.
    Real value() const { return ranges_->join(sum_.value, exponent_); }

  private:
    bool small(const Real& x) const { return math::abs(x) < ranges_->low(); }

    const Ranges<Real>* ranges_;
    kernel::CompensatedReal<Real> sum_;
    Index exponent_ = 0;
};

// The numerators of one triple of holes, first particle fastest. In spin blocks the
// first two holes and particles have the spin `repeated`, the third ones `last`.
template <typename Scalar> struct TripleNumerators {
    Spin repeated, last;
    std::array<Index, 3> holes;
    std::array<Index, 3> particles;                  // their numbers
    std::span<const Scalar> connected;               // W of CC-EQ-031, w of CC-EQ-033
    std::span<const Scalar> singles_part, fock_part; // of U or z
};
template <typename Scalar>
using TriplesObserver = std::function<void(const TripleNumerators<Scalar>&)>;

template <typename Scalar> struct TriplesParts {
    using Real = typename scalar_traits<Scalar>::real_type;
    Real correction{}, connected{}, singles{}, fock{};
    Index peak_bytes = 0;
};

// Bytes of the plan; zero without a triple.
template <typename Scalar> Index triples_plan(const ReferenceSpace<Scalar>& space, Index n);

// E(T) for amplitudes that need not solve anything. Tests shapes, denominators, the
// limit and the amplitudes in this order. The observer, which may be empty, sees
// every triple of holes in loop order.
template <typename Scalar>
TriplesParts<Scalar> evaluate_triples(const ReferenceSpace<Scalar>& space,
                                      const ContractionBackend<Scalar>& backend,
                                      const Amplitudes<Scalar>& t, Index memory_limit,
                                      const TriplesObserver<Scalar>& observer);

// Everything that can be refused before the iteration, so that a run does not fail
// for it after converging: step 1 of solve_with_triples(). A plan equal to the limit is
// accepted. Allocates no charged array.
template <RealScalar Real>
MemoryNeed check_triples(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                         const SolverOptions<Real>& options);

// E(T) of a solution. That its amplitudes belong to the orbitals of `space` is a
// precondition: the energies tested do not depend on the phases of the orbitals.
//
// Errors, in this order: options, shapes, a history without an excitation, energies that
// are not those of the last row or of this reference, internal_error; no row, or a last
// one that does not meet the thresholds of `options`, not_converged; the denominators and
// plans of check_triples; numbers that are not finite, numerical_failure.
template <RealScalar Real>
TriplesCorrection<Real> triples(const ReferenceSpace<Real>& space,
                                const ContractionBackend<Real>& backend,
                                const Solution<Real>& solution, const SolverOptions<Real>& options);

} // namespace mahoqc::cc::detail

#endif

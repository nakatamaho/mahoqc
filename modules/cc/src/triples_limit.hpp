#ifndef MAHOQC_CC_SRC_TRIPLES_LIMIT_HPP
#define MAHOQC_CC_SRC_TRIPLES_LIMIT_HPP

// The limit of the difference between the energies of the two passes of triples_derivative().
// Private to cc and its tests. See docs/design/cc-gradients.md, "Triples".

#include "triples_gradient.hpp"

namespace mahoqc::cc::detail::triples_kernel {

// The magnitude m B^e with the m, e and B of Ranges, or zero with m = 0. Its range is that of
// the exponent, and an operation rounds as one of the type does.
template <RealScalar Real> struct Scaled {
    Real m{};
    Index e = 0;
};

template <RealScalar Real> class ScaledMath {
  public:
    using Number = Scaled<Real>;

    // |x| B^e. A number that is not finite is refused here, so that none enters a sum.
    Number of(const Real& x, Index e = 0) const {
        finite(x, "scale of the triples energies");
        return split(math::abs(x), e);
    }
    // x y for a finite x. In most cases the product alone is to be tested.
    Number times(const Real& x, const Number& y) const {
        const Real size = math::abs(x), m = Real(size * y.m);
        return m >= ranges_.low() && Real(m * ranges_.low()) <= Real(1) ? Number{m, y.e}
                                                                        : times(split(size, 0), y);
    }
    Number times(const Number& x, const Number& y) const {
        return split(Real(x.m * y.m), x.e + y.e);
    }
    // x y / d for d not zero.
    Number ratio(const Number& x, const Number& y, const Number& d) const {
        return split(Real(Real(x.m * y.m) / d.m), x.e + y.e - d.e);
    }
    Number plus(Number x, Number y) const {
        if (x.m == Real(0) || (y.m != Real(0) && x.e < y.e)) {
            std::swap(x, y);
        }
        for (; y.m != Real(0) && y.e < x.e; ++y.e) {
            y.m = Real(y.m / ranges_.base());
        }
        return split(Real(x.m + y.m), x.e);
    }
    Number larger(const Number& x, const Number& y) const {
        if (x.m == Real(0) || y.m == Real(0)) {
            return x.m == Real(0) ? y : x;
        }
        return x.e < y.e || (x.e == y.e && x.m < y.m) ? y : x;
    }
    // sum(u), a sum of magnitudes that are each multiplied by u: in units of B if it exceeds
    // the range of the type.
    template <typename Sum> Number sum_of(Sum&& sum) const {
        const Real plain = sum(Real(1));
        return math::is_finite(plain) ? split(plain, 0)
                                      : of(sum(Real(Real(1) / ranges_.base())), 1);
    }
    // Not finite above the range of the type.
    Real value(const Number& x) const { return ranges_.join(x.m, x.e); }
    const Ranges<Real>& ranges() const { return ranges_; }

  private:
    Number split(Real m, Index e) const {
        if (m == Real(0)) {
            return {};
        }
        ranges_.split(m, e);
        return {m, e};
    }
    Ranges<Real> ranges_;
};

// The sum of such numbers by blocks: plain sums of at most `block` successive terms with the
// same exponent, and a compensated sum of these. Its relative error does not grow with the
// number of blocks.
template <RealScalar Real> class ScaledSum {
  public:
    explicit ScaledSum(const ScaledMath<Real>& arithmetic)
        : math_(&arithmetic), sum_(arithmetic.ranges()) {}
    void add(const Scaled<Real>& x) {
        if (x.m == Real(0)) {
            return;
        }
        if (x.e != exponent_ || terms_ == block) {
            close();
            exponent_ = x.e;
        }
        part_ += x.m;
        ++terms_;
    }
    Scaled<Real> total() {
        close();
        return math_->of(sum_.scaled_value(), sum_.exponent());
    }

  private:
    static constexpr int block = 64;
    void close() {
        if (terms_ > 0) {
            math_->ranges().split(part_, exponent_);
            sum_.add_split(part_, exponent_);
        }
        part_ = Real(0);
        terms_ = 0;
    }

    const ScaledMath<Real>* math_;
    RangeSum<Real> sum_;
    Real part_{};
    Index exponent_ = 0;
    int terms_ = 0;
};

// The scale of the difference of two orders of summation, from the sums of pass 1. All sizes
// are Scaled; only the limits themselves are rounded to the type.
template <RealScalar Real> class EnergyScale {
  public:
    using Number = Scaled<Real>;

    EnergyScale(const ReferenceSpace<Real>& space, const Amplitudes<Real>& t,
                const Real& largest_integral)
        : space_(space), left_(math_), right_{ScaledSum<Real>(math_), ScaledSum<Real>(math_),
                                              ScaledSum<Real>(math_), ScaledSum<Real>(math_)} {
        const bool closed = space.closed_shell;
        Real singles(0), field(0), doubles(0);
        Number lines, columns;
        for (const Spin s : spins) {
            const auto [o, v] = t.counts(s);
            const auto& t1 = t.singles(s);
            const auto& f = space.spin(s).fock;
            for (Index i = 0; i < o; ++i) {
                for (Index a = 0; a < v; ++a) {
                    singles = math::max(singles, Real(math::abs(t1(a, i))));
                    field = math::max(field, Real(math::abs(f(o + a, i))));
                }
            }
        }
        for (const auto& [s, u] : held_pairs) {
            if (closed && s == u) {
                continue;
            }
            const auto& d = t.doubles(s, u);
            const Four<const Real> all(d.data(), d.dimension(0), d.dimension(1), d.dimension(2),
                                       d.dimension(3));
            doubles = math::max(doubles, PackedParticles<Real>::largest_of(
                                             {d.data(), static_cast<std::size_t>(d.size())}));
            lines = math_.larger(lines, math_.larger(row_sum(all), row_sum(all.order(1, 0, 2, 3))));
            columns = math_.larger(columns, math_.larger(row_sum(all.order(0, 2, 1, 3)),
                                                         row_sum(all.order(0, 3, 1, 2))));
        }
        // The numbers of terms of the closed shell, and of three equal spins.
        const auto product = [this](int terms, const Real& x, const Number& y) -> Number {
            return math_.times(math_.times(math_.of(Real(terms)), math_.of(x)), y);
        };
        sizes_[1] = product(closed ? 6 : 18, largest_integral, math_.plus(lines, columns));
        sizes_[2] = product(closed ? 3 : 18, largest_integral, math_.of(singles));
        sizes_[3] = product(closed ? 3 : 9, field, math_.of(doubles));
        sizes_[0] = math_.plus(math_.plus(sizes_[1], sizes_[2]), sizes_[3]);
        spread_size_ = math_.times(math_.of(Real(closed ? 12 : 1)), sizes_[1]);
    }
    EnergyScale(const EnergyScale&) = delete;
    EnergyScale& operator=(const EnergyScale&) = delete;

    // The terms of one triple of holes, for the particles that the energy sums. With W^ the
    // size of the left factor, L the levels and D the denominator, X is multiplied by
    // [rho a_W + W^ (|D| + L) / |D|] g / |D|, the same for the four parts.
    void add(const Denominators<Real>& denominator, Spin s, Spin u,
             const std::array<Index, 3>& holes, const std::array<Index, 3>& particles,
             const Array<Real>& w, const Array<Real>& x, const Array<Real>& y) {
        const bool closed = space_.closed_shell;
        const Index n = particles[0];
        const Number weight =
            math_.of(Real(closed && holes[0] != holes[1] && holes[1] != holes[2] ? 2 : 1));
        each_particle_triple(
            closed, !closed && s == u, n, particles[2], [&](Index a, Index b, Index c) -> void {
                const Index e = a + n * (b + n * c);
                const Real d = math::abs(denominator(holes, a, b, c));
                smallest_ = smallest_ ? math::min(*smallest_, d) : d;
                const Real &own = w.data()[e], &one = x.data()[e], &two = y.data()[e];
                const Number gap = math_.of(d);
                const Number left = closed ? math_.sum_of([&](const Real& unit) -> Real {
                    return spread(w, n, a, b, c, unit);
                })
                                           : math_.of(own);
                const Number reach = math_.sum_of([&](const Real& unit) -> Real {
                    const Real levels = level(s, holes[0], a, unit) + level(s, holes[1], b, unit) +
                                        level(u, holes[2], c, unit);
                    return Real(d * unit) + levels;
                });
                left_.add(math_.ratio(left, weight, gap));
                const Number other = math_.ratio(
                    math_.plus(spread_size_, math_.ratio(left, reach, gap)), weight, gap);
                const std::array<Real, 4> right{Real(Real(own + one) + two), own, one, two};
                finite(right[0], "triples numerator"); // and then each part is finite
                for (std::size_t k = 0; k < right.size(); ++k) {
                    right_[k].add(math_.times(right[k], other));
                }
            });
    }

    // Limits of |E2 - E1| for E(T) and its three parts: factor n e times the scale. One beyond
    // the range of the type is refused.
    std::array<Real, 4> limits(const Real& factor, Index n) {
        const Number rounding =
            math_.times(math_.times(math_.of(factor), math_.of(math::from_integer<Real>(n))),
                        math_.of(scalar_traits<Real>::epsilon()));
        std::array<Real, 4> all;
        for (std::size_t k = 0; k < all.size(); ++k) {
            const Number sum = math_.plus(math_.times(sizes_[k], left_.total()), right_[k].total());
            all[k] = math_.value(math_.times(rounding, sum));
            finite(all[k], "limit of the triples energies");
        }
        return all;
    }
    const std::optional<Real>& smallest() const { return smallest_; }

  private:
    // The largest sum of magnitudes over the second index.
    Number row_sum(const Four<const Real>& d) const {
        Number most;
        for (Index l = 0; l < d.size[3]; ++l) {
            for (Index k = 0; k < d.size[2]; ++k) {
                for (Index i = 0; i < d.size[0]; ++i) {
                    most = math_.larger(most, math_.sum_of([&](const Real& unit) -> Real {
                        Real sum(0);
                        for (Index j = 0; j < d.size[1]; ++j) {
                            sum += Real(math::abs(d(i, j, k, l)) * unit);
                        }
                        return sum;
                    }));
                }
            }
        }
        return most;
    }
    Real level(Spin s, Index i, Index a, const Real& unit) const {
        const auto& c = space_.spin(s);
        return Real(math::abs(c.energies(i)) * unit) +
               Real(math::abs(c.energies(c.counts().occupied + a)) * unit);
    }
    // r of the magnitudes with the magnitudes of its coefficients.
    static Real spread(const Array<Real>& all, Index n, Index a, Index b, Index c,
                       const Real& unit) {
        const auto at = [&](Index p, Index q, Index r) -> Real {
            return Real(math::abs(all.data()[p + n * (q + n * r)]) * unit);
        };
        const Real cyclic = at(b, c, a) + at(c, a, b);
        const Real odd = Real(at(c, b, a) + at(a, c, b)) + at(b, a, c);
        return Real(Real(Real(4) * at(a, b, c)) + cyclic) + Real(Real(2) * odd);
    }

    const ReferenceSpace<Real>& space_;
    ScaledMath<Real> math_;
    std::array<Number, 4> sizes_{}; // a_X of E(T) and of its parts; the second is a_W
    Number spread_size_;            // rho a_W
    ScaledSum<Real> left_;          // of g W^ / |D|
    std::array<ScaledSum<Real>, 4> right_;
    std::optional<Real> smallest_;
};

} // namespace mahoqc::cc::detail::triples_kernel

#endif

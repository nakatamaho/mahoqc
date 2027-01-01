#pragma once
#include "mahoqc/gausslet/line.hpp"
#include "mahoqc/gausslet/map.hpp"
#include "mahoqc/linalg/matrix.hpp"

#include <span>
#include <type_traits>
#include <vector>

// A stored line as one sum of equal primitives, GIN-EQ-107 to GIN-EQ-110, with
// the local bounds GIN-EQ-113, docs/design/gausslet-integrals.md, "Pair factors".

namespace mahoqc::gausslet::detail {

// Bounds and estimates are held in binary64 for every type of the evaluation;
// the design has the rules of their arithmetic.
using Bound = std::type_identity_t<Binary64>;

// |x| as a bound. What would underflow becomes the smallest normal number, and
// a number beyond the range is refused by the conversion.
template <RealScalar Work> Bound bounded(const Work& x) {
    const Bound least = scalar_traits<Bound>::smallest_normal();
    const Bound y = math::convert<Bound>(Work(math::abs(x)));
    return y < least && x != 0 ? least : y;
}

// Upper value of a bound for a decision. The factor covers fewer than 2^22
// roundings of normal nonnegative numbers, as the one before every report does.
inline Bound decisive(const Bound& x) { return x * Bound(1 + scale(Bound(1), -30)); }

// Lower bound of the distance y less a displacement, not below zero. In half
// units 2^-53 the conversion of y and the product cost two; the displacement has
// at most four conversions, three products and two sums, and its product here one
// more; the difference costs one. The factors give 32 to each of the two terms.
inline Bound shortened(const Bound& y, const Bound& move) {
    const Bound part = scale(Bound(1), -48);
    return math::max(Bound(y * Bound(1 - part) - move * Bound(1 + part)), Bound(0));
}

template <RealScalar Work> Bound unit_bound() { return bounded(unit<Work>()); }

// Twice the assumed error of exp in units in the last place, GIN-AS-002. This
// is separate from the assumption for asinh, although the numbers agree.
template <RealScalar Work> Index exponential_units() {
    static_assert(scalar_traits<Work>::name != "binary32", "Prepared in binary64");
    return scalar_traits<Work>::name == "binary64"    ? 2
           : scalar_traits<Work>::name == "binary128" ? 6
                                                      : 1;
}

// Upper bound of exp(-z^2) for z >= 0, never zero.
inline Bound fall(const Bound& z) { return math::exp(Bound(-math::min(Bound(z * z), Bound(700)))); }

// The integer nearest to y and the exact rest, |rest| <= 1/2, from |y|: adding
// one half first is wrong just below a half integer.
template <RealScalar Work> struct Nearest {
    Index integer;
    Work rest;

    explicit Nearest(const Work& y) {
        const Work size = math::abs(y), below = math::floor(size);
        integer = to_index(below);
        rest = size - below;
        if (rest > Work(1) / 2) {
            ++integer;
            rest -= 1;
        }
        if (y < 0) {
            integer = -integer;
            rest = -rest;
        }
    }
};

inline constexpr Index cells_per_site = 16;

// floor(16 y/stride) with the exact quotient of the number y.
template <RealScalar Work> Index cell_of(const Work& y, Index stride) {
    const Work size = math::abs(y), below = math::floor(size);
    const Work part = Work(size - below) * math::from_integer<Work>(cells_per_site); // exact
    const Work whole = math::floor(part);
    const Index n = cells_per_site * to_index(below) + to_index(whole);
    if (!(y < 0))
        return n / stride;
    return -(n / stride) - (n % stride != 0 || whole != part ? 1 : 0);
}

// The primitives of the function at site zero for one goal of `bits`. The kept
// ones are |m| <= reach() of the amplitudes and |i| <= near() around a point.
template <RealScalar Work> class Primitives {
  public:
    Primitives(const Amplitudes<Work>& line, const Work& preparation, Index bits)
        : half_(-line.taps.first), exponential_(exponential_units<Work>()) {
        const Shape<Work> shape(line);
        stride_ = shape.stride;
        const Work rho = shape.rho.value;
        curve_ = 1 / Work(2 * rho * rho);
        width_ = bounded(rho);
        unit_ = unit_bound<Work>();
        height_ = bounded(shape.amplitude.upper());
        rate_ = bounded(curve_);
        Bound storage(0);
        for (Index m = -half_; m <= half_; ++m) {
            const Ball<Work> c = tap(line, m);
            values_.push_back(math::convert<Bound>(c.value));
            sizes_.push_back(bounded(c.upper()));
            norm_ += sizes_.back();
            peak_ = math::max(peak_, sizes_.back());
            storage += bounded(c.radius);
        }
        prepared_ = height_ * (bounded(preparation) + storage) +
                    (bounded(shape.amplitude.radius) + unit_ * height_) * norm_;
        cut(bits);
        const Work height = shape.amplitude.value;
        for (Index m = -reach_; m <= reach_; ++m)
            scaled_.push_back(height * tap(line, m).value);
        for (Index i = 0; i <= near_; ++i)
            fall_.push_back(math::exp(Work(-curve_ * math::from_integer<Work>(i * i))));
        const Bound spread = bounded(shape.rho.radius) / (unit_ * width_);
        count_primitives(Bound(2 + 2 * spread));
        bound_cells(bits);
    }

    Index stride() const { return stride_; }
    Index reach() const { return reach_; } // M
    Index near() const { return near_; }   // K
    // Amplitude c_m times the height, for |m| <= reach().
    const Work& scaled(Index m) const { return scaled_[static_cast<std::size_t>(m + reach_)]; }

    // Errors of every value of the function: GIN-EQ-110, the stored line, and
    // the primitives in the arithmetic of the type.
    const Bound& dropped() const { return dropped_; }
    const Bound& prepared() const { return prepared_; }
    const Bound& computed() const { return computed_; }
    // Absolute amplitudes dropped on each side, and beta of GIN-EQ-110.
    const Bound& left() const { return left_; }
    const Bound& right() const { return right_; }
    const Bound& beta() const { return beta_; }

    // GIN-EQ-113: |G| and |G'| on the cell [cell, cell + 1]/16, and everywhere.
    Bound value(Index cell) const { return inside(cell) ? cell_value_[index(cell)] : end_value_; }
    Bound slope(Index cell) const { return inside(cell) ? cell_slope_[index(cell)] : end_slope_; }
    const Bound& largest() const { return largest_; }
    const Bound& curvature() const { return curvature_; } // of |G''|
    Index end() const { return end_; }                    // sites after which the bounds only fall

    // Bound of |G|, |G'|, |G''| and of the integral of |G| at once, for the range
    // of the bounds only.
    Bound most() const {
        const Bound sigma = width_ / strides(), sum = 1 + sigma + 1 / sigma;
        return 1 + height_ * norm_ * sum * sum;
    }
    // Longest sums behind one bound: all stored amplitudes, then cells of a site.
    Index additions() const { return 2 * half_ + 1 + half_ / stride_ + 2; }

    // Bound of the integral of |G|.
    Bound area() const {
        return math::sqrt(Bound(2 * math::pi<Bound>())) * width_ / strides() * height_ * norm_;
    }

    // Adds weight g(y - m) to sums[m - first], GIN-EQ-109. Rows outside carry
    // no kept amplitude.
    void add(const Work& y, const Work& weight, Index first, std::span<Work> sums) const {
        const Nearest<Work> at(y);
        const Index row = at.integer - first, rows = size(sums.size());
        if (row + near_ < 0 || row - near_ >= rows)
            return;
        const auto put = [&](Index k, const Work& x) {
            if (k >= 0 && k < rows)
                sums[static_cast<std::size_t>(k)] += x;
        };
        const Work ratio = math::exp(Work(2 * curve_ * at.rest)), inverse = 1 / ratio;
        Work up = weight * math::exp(Work(-curve_ * at.rest * at.rest)), down = up;
        put(row, up);
        for (Index i = 1; i <= near_; ++i) {
            const Work& tabulated = fall_[static_cast<std::size_t>(i)];
            up *= ratio;
            down *= inverse;
            put(row + i, Work(up * tabulated));
            put(row - i, Work(down * tabulated));
        }
    }

    // Bound of the weights sum_p step |G(u_p)| of all nodes with |u| > halo, on
    // both sides together: cells of one site, then an integral, GIN-TR-009.
    Bound beyond(Index halo) const {
        const Index end = std::max(halo, half_ / stride_ + 1);
        const Bound sigma = width_ / strides();
        Bound result(0);
        for (Index m = -half_; m <= half_; ++m) {
            const Bound c = math::max(sizes_[at(m)], sizes_[at(-m)]);
            const Bound center = math::from_integer<Bound>(m) / strides();
            Bound own(0);
            for (Index k = halo; k < end; ++k) {
                const Bound low = math::from_integer<Bound>(k) - center, high = -low - 1;
                const Bound z = math::max(math::max(low, high), Bound(0)) / sigma;
                own += fall(Bound(z / math::sqrt(Bound(2))));
            }
            const Bound z = (math::from_integer<Bound>(end) - center) / sigma;
            const Bound rest = math::erfc(Bound(math::min(z, Bound(36)) / math::sqrt(Bound(2))));
            result += c * Bound(own + sigma * math::sqrt(Bound(math::pi<Bound>() / 2)) * rest);
        }
        return 2 * height_ * result;
    }

  private:
    std::size_t at(Index m) const { return static_cast<std::size_t>(m + half_); }
    Bound strides() const { return math::from_integer<Bound>(stride_); }
    bool inside(Index cell) const {
        return cell >= -cells_per_site * end_ && cell < cells_per_site * end_;
    }
    std::size_t index(Index cell) const {
        return static_cast<std::size_t>(cell + cells_per_site * end_);
    }

    // The smallest K and M with beta and both dropped sums at most 2^-(bits+17),
    // decided on upper values: one amplitude may be kept without need.
    void cut(Index bits) {
        // rate (K + 1/2)^2 >= (bits + 17) ln 2 and rate (K + 1)^2 <= 600 exclude
        // each other beyond this goal; the share itself would underflow later.
        require(math::from_integer<Bound>(bits + 17) * math::log(Bound(2)) <= 600,
                ErrorKind::unsupported, "Goal too small for pair factors");
        const Bound share = scale(Bound(1), -(bits + 17));
        // A lower bound of the rate, since both terms fall with it.
        const Bound rate = rate_ * Bound(1 - scale(Bound(1), -30));
        Bound order(0);
        for (near_ = 0;; ++near_) {
            // The factors of GIN-EQ-109 are at most the exponential of this. It
            // grows with K, so the search ends.
            order = math::from_integer<Bound>(near_ + 1);
            require(decisive(Bound(rate_ * order * order)) <= 600, ErrorKind::unsupported,
                    "Primitives too narrow for pair factors");
            const Bound edge = math::from_integer<Bound>(2 * near_ + 1) / 2;
            beta_ = fall(Bound(math::sqrt(rate) * edge));
            if (decisive(beta_) <= share)
                break;
        }
        for (reach_ = half_; reach_ > 0; --reach_) {
            const Bound left = left_ + sizes_[at(-reach_)], right = right_ + sizes_[at(reach_)];
            if (!(decisive(Bound(left + right)) <= share))
                break;
            left_ = left;
            right_ = right;
        }
        const Bound series = 2 * beta_ * peak_ / -math::expm1(Bound(-2 * rate * order));
        dropped_ = height_ * Bound(left_ + right_ + math::min(Bound(beta_ * norm_), series));
    }

    // The count after GIN-EQ-110; `error` is that of the rate in units.
    void count_primitives(const Bound& error) {
        const Bound e = math::from_integer<Bound>(exponential_);
        Bound sum(0);
        for (Index i = -near_; i <= near_; ++i) {
            const Bound k = math::from_integer<Bound>(i < 0 ? -i : i);
            const Bound far = k + Bound(1) / 2,
                        close = math::max(Bound(k - Bound(1) / 2), Bound(0));
            const Bound units = (error + 2) * rate_ * far * far + (e + 2) * k + 2 * e + 2;
            sum += units * math::exp(Bound(-rate_ * close * close));
        }
        computed_ = unit_ * height_ * peak_ * sum;
    }

    // Cells of 1/16 with samples at distance 1/128, both ends included, from all
    // amplitudes. The values are those of binary64 with their error added.
    void bound_cells(Index bits) {
        const Index samples = 8, density = cells_per_site * samples;
        const Bound sigma = width_ / strides(), scale_one = height_ / sigma;
        const Bound far =
            math::sqrt(Bound(2 * math::from_integer<Bound>(bits + 60) * math::log(Bound(2))));
        const Bound last = (math::from_integer<Bound>(half_) + width_ * far) / strides();
        end_ = to_index(math::ceil(last));
        curvature_ = scale_one / sigma * norm_;
        // Products and sums of one sample, the rounding of z and of the exponential.
        const Bound rounding = math::from_integer<Bound>(2 * half_ + 40) * unit_bound<Bound>();
        const auto sample = [&](Index k, bool absolute) -> std::array<Bound, 2> {
            const Bound u = math::from_integer<Bound>(k) / math::from_integer<Bound>(density);
            Bound value(0), slope(0);
            for (Index m = -half_; m <= half_; ++m) {
                const Bound z = (u - math::from_integer<Bound>(m) / strides()) / sigma;
                if (!absolute && math::abs(z) > 38)
                    continue; // below 2^-1000, inside the error
                const Bound g = (absolute ? sizes_[at(m)] : values_[at(m)]) *
                                math::exp(Bound(-math::min(Bound(z * z / 2), Bound(700))));
                value += g;
                slope += (absolute ? math::abs(z) : z) * g;
            }
            return {Bound(height_ * (math::abs(value) + rounding * norm_)),
                    Bound(scale_one * (math::abs(slope) + rounding * norm_))};
        };
        const Bound half_distance = 1 / math::from_integer<Bound>(2 * density);
        std::array<Bound, 2> before = sample(-end_ * density, false);
        for (Index cell = -cells_per_site * end_; cell < cells_per_site * end_; ++cell) {
            std::array<Bound, 2> most = before;
            for (Index k = 1; k <= samples; ++k) {
                before = sample(cell * samples + k, false);
                for (std::size_t r = 0; r < 2; ++r)
                    most[r] = math::max(most[r], before[r]);
            }
            const Bound slope = most[1] + half_distance * bend(cell);
            cell_slope_.push_back(slope);
            cell_value_.push_back(most[0] + half_distance * slope);
            largest_ = math::max(largest_, cell_value_.back());
        }
        // From there on the absolute sums fall on both sides.
        for (const Index side : {-end_, end_}) {
            const std::array<Bound, 2> edge = sample(side * density, true);
            end_value_ = math::max(end_value_, edge[0]);
            end_slope_ = math::max(end_slope_, edge[1]);
        }
        largest_ = math::max(largest_, end_value_);
    }

    // Bound of |G''| on one cell, the first part of GIN-EQ-113.
    Bound bend(Index cell) const {
        const Bound low = math::from_integer<Bound>(cell) / cells_per_site;
        const Bound high = math::from_integer<Bound>(cell + 1) / cells_per_site;
        const Bound sigma = width_ / strides();
        Bound result(0);
        for (Index m = -half_; m <= half_; ++m) {
            const Bound center = math::from_integer<Bound>(m) / strides();
            const Bound z =
                math::max(math::max(Bound(low - center), Bound(center - high)), Bound(0)) / sigma;
            // Smaller by the rounding of z, as a lower bound of the distance.
            const Bound square = z * z * Bound(1 - scale(Bound(1), -40));
            result +=
                sizes_[at(m)] *
                (square < 3 ? Bound(1)
                            : Bound((square - 1) *
                                    math::exp(Bound(-math::min(Bound(square / 2), Bound(700))))));
        }
        return height_ / (sigma * sigma) * result;
    }

    Index half_, exponential_, stride_ = 0, reach_ = 0, near_ = 0, end_ = 0;
    Work curve_; // 1/(2 rho^2)
    Bound width_{}, unit_{}, height_{}, rate_{}, norm_{}, peak_{};
    Bound dropped_{}, prepared_{}, computed_{}, left_{}, right_{}, beta_{};
    std::vector<Bound> values_, sizes_, cell_value_, cell_slope_;
    Bound end_value_{}, end_slope_{}, largest_{}, curvature_{};
    std::vector<Work> scaled_, fall_;
};

} // namespace mahoqc::gausslet::detail

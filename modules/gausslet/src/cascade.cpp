#include "mahoqc/gausslet/cascade.hpp"
#include "certificate.hpp"
#include "mahoqc/gausslet/refinement.hpp"

#include <algorithm>
#include <cstddef>

namespace mahoqc::gausslet {
#if defined(MAHOQC_ENABLE_MPFR)
namespace {
using detail::accumulate;
using detail::integer;
using detail::require;
using detail::upper;

template <RealScalar Real> class Preparer {
    using I = detail::Interval<Real>;
    using U = detail::Upper<Real>;
    using Half = std::vector<Real>; // even sequence, n >= 0

    struct Mask {
        Half taps;
        Real radius;
        std::vector<U> norm, error; // weighted with the dilated offsets
    };

    const LineSpec& spec;
    const Request& request;
    const std::size_t orders;
    const long bits = scalar_traits<Real>::precision();
    detail::FineGram<Real> gram;
    std::vector<Mask> masks;
    std::vector<U> factor; // observable sensitivity over the share, per order
    U row_factor;          // of the Gram row, before the amplitude norms
    U gram_sum;
    Half samples; // S^(-1/2) at 2 pi k/N for 0 <= k <= N/2
    Preparation<Real> result;

  public:
    Preparer(const LineSpec& s, const Request& r)
        : spec(s), request(r), orders(static_cast<std::size_t>(r.order) + 1) {}

    Preparation<Real> run() {
        gram = detail::fine_gram<Real>(spec.width, request.order,
                                       scalar_traits<Real>::epsilon() / 256);
        gram_sum = gram.norm[0] + gram.error[0] + gram.tail[0];
        scales();
        if (!load())
            return retry(2 * bits, "Refinement stagnation");
        Index support = 0, stride = 1;
        for (const Mask& mask : masks) {
            support = detail::add(support, stride * (detail::size(mask.taps.size()) - 1));
            stride = detail::triple(stride);
        }
        for (Index radius = 16; radius + support <= request.radius_cap; radius *= 2) {
            if (4 * radius > request.sample_cap)
                break;
            sample(4 * radius);
            const Half q = transform(radius);
            const auto certificate = detail::certify(q, gram, request.order);
            result.products += certificate.products;
            const bool valid = certificate.residual.back() < 1 && certificate.mass > 0;
            if (valid && attempt(q, certificate))
                return std::move(result);
            if (result.retry_bits > 0)
                return std::move(result);
            // Estimate of the tap rounding alone, not a bound. It decides only
            // between more taps and more bits, never acceptance.
            U taps;
            const Half flat(q.size(), scalar_traits<Real>::epsilon() * samples.back());
            const auto floor = detail::norms(flat, request.order);
            Real worst(0);
            for (std::size_t m = 0; m < orders; ++m) {
                const U chain = detail::chain<Real>(radius) * certificate.norm[m];
                const U cost = (floor[m] + chain) * certificate.norm[m] * certificate.norm[m] *
                               gram.norm[m] * sensitivity(m, U(Real(1))) * product(m, 0);
                worst = std::max(worst, cost.v);
            }
            if (!(worst < 1))
                return retry(bits + detail::exponent_of(worst) + 8, "Rounding floor");
        }
        throw Error(ErrorKind::not_converged, "Inverse-root radius or sample limit");
    }

  private:
    Preparation<Real> retry(long need, std::string_view reason) {
        Preparation<Real> report = std::move(result);
        report.root = {};
        report.line = {};
        report.shares.clear();
        report.retry_bits = static_cast<int>(std::min(need, 65536L));
        report.reason = reason;
        return report;
    }

    static I pi() {
        I z;
        mpfr_const_pi(z.lo.get_mpfr_t(), MPFR_RNDD);
        mpfr_const_pi(z.hi.get_mpfr_t(), MPFR_RNDU);
        return z;
    }

    // Suprema and absolute moments of one normalized primitive in units of
    // the final spacing, divided by a quarter of 2^-p.
    void scales() {
        const int stages = static_cast<int>(spec.stages.size());
        const I one(Real(1)), a = integer<Real>(detail::power_of_three(stages));
        const I rho =
            integer<Real>(spec.width.numerator).divided(integer<Real>(spec.width.denominator));
        const U unit(math::integer_power(Real(2), Index(request.bits) + 2));
        // int g_0 = (2 sqrt(pi) s)^(1/2), and |n+rho v|^m/(1+|n|)^m is at
        // most the convex mean of one and |rho v|^m. E|v|^m <= (m-1)!!.
        const I area = ((pi().radical() * rho) * integer<Real>(2)).radical();
        I scale = area.divided(a.radical()), power = one;
        std::vector<I> factorial{one, one};
        for (std::size_t m = 0; m < orders; ++m) {
            if (m >= 2)
                factorial.push_back(factorial[m - 2] * integer<Real>(static_cast<Index>(m) - 1));
            const Real moment = std::max(Real(1), (power * factorial[m]).hi);
            factor.push_back(unit * U(scale.hi) * U(moment));
            scale = scale.divided(a);
            power = power * rho;
        }
        // |g_0|, |y g_0| and |(y^2-1) g_0| do not exceed (pi s^2)^(-1/4).
        I value = a.radical().divided((pi().radical() * rho).radical());
        for (int r = 0; r <= 2; ++r) {
            factor[0].v = std::max(factor[0].v, (unit * U(value.hi)).v);
            value = (value * a).divided(rho);
        }
        row_factor = unit * gram_sum;
    }

    // Scale of an unweighted error e also covers the Gram row through both
    // legs and their product: ||d+e||^2 - ||d||^2 <= (2||d||+e)e.
    U sensitivity(std::size_t m, const U& legs) const {
        U z = factor[m];
        if (m == 0)
            z.v = std::max(z.v, (row_factor * legs).v);
        return z;
    }

    bool load() {
        Index stride = 1;
        for (const Stage& stage : spec.stages) {
            std::vector<Real> center;
            for (const Dyadic& x : stage.center) {
                const Stored<Real> value = store<Real>(x);
                if (value.error != 0)
                    throw Error(ErrorKind::invalid_input, "Branch center needs more bits");
                center.push_back(value.value);
            }
            Mask mask;
            Real radius;
            try {
                const Refined<Real> refined =
                    refine(stage.family, center, stage.exponent, static_cast<int>(bits) - 96,
                           [](const Evidence<Real>&) {});
                const auto& column = refined.bank.columns[0];
                radius = refined.tap_radius;
                const std::size_t origin = static_cast<std::size_t>(-column.first);
                for (std::size_t n = 0; n <= origin; ++n) {
                    const Real &right = column.values[origin + n],
                               &left = column.values[origin - n];
                    // The exact filter is even: one radius covers both signs.
                    require(math::abs(Real(right - left)) <= 2 * radius, "Asymmetric mask");
                    mask.taps.push_back(right);
                }
            } catch (const Error& e) {
                if (e.kind() != ErrorKind::not_converged)
                    throw;
                return false;
            }
            mask.radius = radius;
            mask.norm = detail::norms(mask.taps, request.order, stride);
            mask.error = detail::norms(Half(mask.taps.size(), radius), request.order, stride);
            masks.push_back(std::move(mask));
            stride = detail::triple(stride);
        }
        return true;
    }

    // Norms of all exact factors from stage `first` on.
    U product(std::size_t m, std::size_t first) const {
        U z(Real(1));
        for (std::size_t r = first; r < masks.size(); ++r)
            z = z * (masks[r].norm[m] + masks[r].error[m]);
        return z;
    }

    // GLT-EQ-101, positive images paired about the nearest one.
    Real spectrum(Index k, Index count) {
        const Real rho = math::from_integer<Real>(spec.width.numerator) /
                         math::from_integer<Real>(spec.width.denominator);
        const Real pi = math::pi<Real>(), epsilon = scalar_traits<Real>::epsilon();
        const auto image = [&](Index l) -> Real {
            ++result.exponentials;
            // Exact integer position in units of 2 pi/N.
            const Real x = 2 * pi * rho * math::from_integer<Real>(k + l * count) /
                           math::from_integer<Real>(count);
            return math::exp(Real(-x * x));
        };
        Real sum = image(0), last = sum;
        for (Index l = 1; l < 4096; ++l) {
            const Real left = image(-l);
            sum += left + image(l);
            // The left image is the nearer one. Its ratios fall, and those on
            // the right are smaller, so each omitted side is below left ratio/(1-ratio).
            const Real ratio = left / last;
            if (left * ratio < epsilon * sum * (1 - ratio) / 8)
                return 2 * math::sqrt(pi) * rho * sum;
            last = left;
        }
        throw Error(ErrorKind::not_converged, "Spectral image range");
    }

    void sample(Index count) {
        // Every old sample is an even one of the doubled period.
        Half next(static_cast<std::size_t>(count / 2 + 1), Real(0));
        for (std::size_t k = 0; k < next.size(); ++k) {
            if (!samples.empty() && k % 2 == 0)
                next[k] = samples[k / 2];
            else
                next[k] = 1 / math::sqrt(spectrum(static_cast<Index>(k), count));
        }
        samples = std::move(next);
        result.samples = count;
    }

    // Direct cosine sums. Sampling alias is left to the certificate.
    Half transform(Index radius) {
        const Index count = result.samples, half = count / 2;
        const Real step = 2 * math::pi<Real>() / math::from_integer<Real>(count);
        Half cosine, q;
        for (Index k = 0; k <= half; ++k)
            cosine.push_back(math::cos(Real(step * math::from_integer<Real>(k))));
        for (Index n = 0; n <= radius; ++n) {
            Real sum = (samples.front() + (n % 2 ? Real(-samples.back()) : samples.back())) / 2;
            for (Index k = 1, phase = n; k < half; ++k, phase = (phase + n) % count)
                accumulate(sum, samples[static_cast<std::size_t>(k)],
                           cosine[static_cast<std::size_t>(std::min(phase, count - phase))]);
            result.cosines += half + 1;
            q.push_back(2 * sum / math::from_integer<Real>(count));
        }
        return q;
    }

    bool attempt(const Half& q, const detail::Certificate<Real>& certificate) {
        const std::size_t count = masks.size();
        const U split = upper<Real>(static_cast<Index>(count));
        std::vector<U> before = certificate.norm;
        std::vector<Real> root, mask_worst(orders, Real(0)), sum_worst(orders, Real(0));
        std::vector<U> total;
        // Per source and order, already multiplied by all later factors.
        std::vector<std::vector<U>> from_mask, from_sum;
        for (std::size_t m = 0; m < orders; ++m) {
            root.push_back(detail::correction(certificate.norm[m], certificate.residual[m]));
            total.push_back(U(root[m]) * product(m, 0));
        }
        Half line = q;
        Index stride = 1;
        for (std::size_t r = 0; r < count; ++r) {
            const Mask& mask = masks[r];
            const Index extent = detail::size(mask.taps.size()) - 1;
            const Index old = detail::size(line.size()) - 1, reach = old + stride * extent;
            Half next;
            for (Index n = 0; n <= reach; ++n) {
                Real sum(0);
                for (Index k = -extent; k <= extent; ++k) {
                    const Index i = n - stride * k, j = i < 0 ? -i : i;
                    if (j > old)
                        continue;
                    accumulate(sum, line[static_cast<std::size_t>(j)],
                               mask.taps[static_cast<std::size_t>(k < 0 ? -k : k)]);
                    ++result.products;
                }
                next.push_back(sum);
            }
            const U rounding = detail::chain<Real>(2 * extent + 1);
            from_mask.emplace_back();
            from_sum.emplace_back();
            for (std::size_t m = 0; m < orders; ++m) {
                const U later = product(m, r + 1);
                from_mask[r].push_back(before[m] * mask.error[m] * later);
                from_sum[r].push_back(before[m] * mask.norm[m] * rounding * later);
                total[m] = total[m] + from_mask[r][m] + from_sum[r][m];
            }
            line = std::move(next);
            before = detail::norms(line, request.order);
            stride = detail::triple(stride);
        }
        const U legs = before[0] + before[0] + total[0];
        result.shares.clear();
        Real precision(0);
        bool passed = true;
        for (std::size_t m = 0; m < orders; ++m) {
            const U scale = sensitivity(m, legs);
            U sums, filters;
            Shares<Real> share;
            for (std::size_t r = 0; r < count; ++r) {
                const U filter = from_mask[r][m] * scale, sum = from_sum[r][m] * scale;
                precision = std::max({precision, (filter * split).v, (sum * split).v});
                filters = filters + filter;
                sums = sums + sum;
                share.mask_stages.push_back(Real(filter.v / 4));
                share.convolution_stages.push_back(Real(sum.v / 4));
            }
            const U inverse = U(root[m]) * product(m, 0) * scale;
            passed = passed && inverse.v <= 1;
            share.root = inverse.v / 4;
            share.masks = filters.v / 4;
            share.convolutions = sums.v / 4;
            share.residual = certificate.residual[m];
            share.root_error = root[m];
            share.total_error = total[m].v;
            result.shares.push_back(std::move(share));
        }
        // A root error still dominated by truncation inflates every scale.
        if (!passed)
            return false;
        if (!(precision <= 1)) {
            result = retry(bits + detail::exponent_of(precision) + 8, "Mask or convolution share");
            return false;
        }
        result.root = mirror(q);
        result.line.taps = mirror(line);
        result.line.storage.assign(result.line.taps.values.size(), Real(0));
        result.line.width = spec.width;
        result.line.stages = static_cast<int>(count);
        result.line.preparation = total[0].v;
        for (const Mask& mask : masks)
            result.masks.push_back({mask.taps, mask.radius});
        result.mass = certificate.mass;
        return true;
    }

    static Sequence<Real> mirror(const Half& half) {
        Sequence<Real> z;
        z.first = 1 - detail::size(half.size());
        z.values.assign(half.rbegin(), half.rend());
        z.values.insert(z.values.end(), half.begin() + 1, half.end());
        return z;
    }
};
} // namespace

FineTable fine_table(WidthRatio width, int bits) {
    detail::check_width(width);
    if (bits < 2 || scalar_traits<MultiPrecision>::precision() < bits + 64)
        throw Error(ErrorKind::invalid_input, "Insufficient work precision");
    return detail::enclose_fine<MultiPrecision>(width, bits);
}

Preparation<MultiPrecision> prepare(const LineSpec& spec, const Request& request) {
    detail::check_width(spec.width);
    const long bits = scalar_traits<MultiPrecision>::precision();
    if (spec.stages.empty() || request.order < 0 || request.bits < 2)
        throw Error(ErrorKind::invalid_input, "Invalid line request");
    if (spec.stages.size() > 8 || request.order > 64 || request.radius_cap > 16384 ||
        request.sample_cap > 131072 || request.bits > 4096)
        throw Error(ErrorKind::unsupported, "Line request limits");
    if (request.radius_cap < 16 || request.sample_cap < 64)
        throw Error(ErrorKind::invalid_input, "Empty radius or sample range");
    if (bits < 256 || bits > 4096 || bits < 2 * long(request.bits))
        throw Error(ErrorKind::invalid_input, "Insufficient work precision");
    return Preparer<MultiPrecision>(spec, request).run();
}
#endif
} // namespace mahoqc::gausslet

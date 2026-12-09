#ifndef MAHOQC_INTEGRALS_BOYS_HPP
#define MAHOQC_INTEGRALS_BOYS_HPP

// The Boys function F_0(w), ..., F_nmax(w) (BOY-EQ-001) by the algorithm of
// docs/design/integrals.md, "Boys function": the convergent series
// (BOY-EQ-005 to BOY-EQ-007) or the asymptotic expansion (BOY-EQ-009 to
// BOY-EQ-013) for the top order, then the downward recursion (BOY-EQ-004).
// One algorithm for every scalar type; its thresholds are functions of the
// precision p of Real. The range minimum t_min of docs/design/integrals.md,
// "Range of the scalar type", is defined here because the Boys function is
// its first user.
//
// All arithmetic is in Real, rounding to nearest, without fused operations:
// every intermediate is stored in a named variable.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace mahoqc::integrals {

// The algorithmic thresholds of the Boys function for the precision of Real
// (docs/design/integrals.md, "Boys function"); written to the output.
template <RealScalar Real> struct BoysThresholds {
    std::int64_t asymptotic_minimum_argument; // w_p
    Real series_relative_tolerance;           // 2^-(p+1)
};

// w_p = ceil(((p + 3) * 6932 + 14300) / 20000), computed in std::int64_t.
std::int64_t boys_asymptotic_minimum_argument(long precision);

template <RealScalar Real> BoysThresholds<Real> boys_thresholds() {
    const long p = scalar_traits<Real>::precision();
    // 2^-(p+1), exact: integer_power forms 2^(p+1) exactly and divides 1 by it.
    const Real tolerance = math::integer_power(Real(2), -(Index{p} + 1));
    return BoysThresholds<Real>{boys_asymptotic_minimum_argument(p), tolerance};
}

// The thresholds of the range checks for Real (docs/design/integrals.md,
// "Range of the scalar type"); written to the output.
template <RealScalar Real> struct RangeThresholds {
    Real minimum_magnitude; // t_min
    Real cofactor_limit;    // 2^p
};

// t_min = n_min for the IEEE types, which have subnormal numbers, and
// t_min = 2^p n_min for mpfr, which has none; n_min is the smallest positive
// normal number. Both are formed exactly by scaling with a power of two.
template <RealScalar Real> RangeThresholds<Real> range_thresholds() {
    const long p = scalar_traits<Real>::precision();
    const Real power = math::integer_power(Real(2), Index{p});
    const Real smallest_normal = scalar_traits<Real>::smallest_normal();
    Real minimum = smallest_normal;
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        minimum = smallest_normal * power;
    }
    return RangeThresholds<Real>{minimum, power};
}

namespace detail {

// What the algorithm did for one call, for the tests
// (docs/verification/integrals.md, "Boys function references": the loop
// index j and the term counts k_e and J).
struct BoysTrace {
    bool asymptotic = false;            // which branch evaluated the top order
    std::int64_t series_last_term = 0;  // k_e of the series branch
    std::int64_t asymptotic_index = 0;  // j of the asymptotic branch
    std::int64_t asymptotic_terms = 0;  // J = nmax + j
    bool exponential_subnormal = false; // exp(-w) below the smallest normal number
};

[[noreturn]] void throw_boys_defect(const std::string& detail);

// The quantities of the Boys algorithm that depend on the precision only:
// the thresholds, the loop target 2^-(p+2) of the asymptotic branch, and
// sqrt(pi). Formed once per scalar type and run (a process has one precision,
// docs/design/runtime-model.md, "Numerical context"), on the first call, which
// must follow the establishment of the numerical context.
template <RealScalar Real> struct BoysConstants {
    BoysThresholds<Real> thresholds;
    RangeThresholds<Real> range;
    Real asymptotic_target; // 2^-(p+2)
    Real root_pi;           // sqrt(pi)
};

template <RealScalar Real> BoysConstants<Real> make_boys_constants() {
    const long p = scalar_traits<Real>::precision();
    const Real pi = math::pi<Real>();
    return BoysConstants<Real>{boys_thresholds<Real>(), range_thresholds<Real>(),
                               math::integer_power(Real(2), -(Index{p} + 2)), math::sqrt(pi)};
}

template <RealScalar Real> const BoysConstants<Real>& boys_constants() {
    static const BoysConstants<Real> constants = make_boys_constants<Real>();
    return constants;
}

// The algorithm, with an optional trace. See integrals::boys_function.
template <RealScalar Real>
bool boys_function(int max_order, const Real& w, std::vector<Real>& values, BoysTrace* trace) {
    if (max_order < 0) {
        throw_boys_defect("negative top order " + std::to_string(max_order));
    }
    if (!math::is_finite(w) || w < Real(0)) {
        throw_boys_defect("the argument is negative or not finite");
    }
    const std::int64_t n = max_order;
    const BoysConstants<Real>& constants = boys_constants<Real>();
    const BoysThresholds<Real>& thresholds = constants.thresholds;
    const RangeThresholds<Real>& range = constants.range;
    values.assign(static_cast<std::size_t>(n) + 1, Real(0));

    const Real two_w = Real(2) * w;
    const Real exponential = math::exp(Real(-w));
    if (trace != nullptr) {
        *trace = BoysTrace{};
        trace->exponential_subnormal = exponential < scalar_traits<Real>::smallest_normal();
    }

    // Branch: asymptotic for w >= max(2 nmax + 1, w_p), compared exactly.
    const std::int64_t switching = (2 * n + 1 > thresholds.asymptotic_minimum_argument)
                                       ? 2 * n + 1
                                       : thresholds.asymptotic_minimum_argument;
    Real top = Real(0);
    if (w >= math::from_integer<Real>(switching)) {
        // Asymptotic branch (BOY-EQ-009 to BOY-EQ-013).
        const Real& root_pi = constants.root_pi;
        const Real root_w = math::sqrt(w);
        const Real ratio = root_pi / root_w;
        Real leading = ratio / Real(2);
        for (std::int64_t i = 1; i <= n; ++i) {
            const Real factor = math::from_integer<Real>(2 * i - 1) / two_w;
            leading = leading * factor;
        }
        // The smallest j >= 0 with r_j <= 2^-(p+2), r_j computed in Real.
        const Real& target = constants.asymptotic_target;
        const Real root_product = root_pi * root_w;
        Real remainder = exponential / root_product;
        std::int64_t j = 0;
        while (remainder > target) {
            ++j;
            // The loop stops at some j <= floor(w) (docs/design/integrals.md,
            // "Proof of the loop bound"); j > w means j > floor(w).
            if (math::from_integer<Real>(j) > w) {
                throw_boys_defect("the asymptotic loop passed its bound floor(w)");
            }
            const Real factor = math::from_integer<Real>(2 * j - 1) / two_w;
            remainder = remainder * factor;
        }
        const std::int64_t terms = n + j;
        Real coefficient = Real(1);
        Real coefficient_sum = Real(0);
        for (std::int64_t k = 0; k < terms; ++k) {
            if (k > 0) {
                const Real factor = math::from_integer<Real>(2 * n + 1 - 2 * k) / two_w;
                coefficient = coefficient * factor;
            }
            coefficient_sum = coefficient_sum + coefficient;
        }
        const Real scale = exponential / two_w;
        const Real correction = scale * coefficient_sum;
        top = leading - correction;
        if (trace != nullptr) {
            trace->asymptotic = true;
            trace->asymptotic_index = j;
            trace->asymptotic_terms = terms;
        }
    } else {
        // Series branch (BOY-EQ-005 to BOY-EQ-007).
        Real term = Real(1) / math::from_integer<Real>(2 * n + 1);
        Real sum = term;
        const Real four_w = Real(4) * w;
        std::int64_t k = 0;
        while (true) {
            ++k;
            const Real product = term * two_w;
            term = product / math::from_integer<Real>(2 * n + 2 * k + 1);
            sum = sum + term;
            const Real limit = thresholds.series_relative_tolerance * sum;
            if (four_w <= math::from_integer<Real>(2 * n + 2 * k + 3) && term <= limit) {
                break;
            }
        }
        top = exponential * sum;
        if (trace != nullptr) {
            trace->series_last_term = k;
        }
    }
    values[static_cast<std::size_t>(n)] = top;

    // Downward recursion (BOY-EQ-004).
    for (std::int64_t order = n - 1; order >= 0; --order) {
        const Real scaled = two_w * values[static_cast<std::size_t>(order) + 1];
        const Real numerator = scaled + exponential;
        values[static_cast<std::size_t>(order)] =
            numerator / math::from_integer<Real>(2 * order + 1);
    }

    // Range: every value finite and at least t_min.
    for (const Real& value : values) {
        if (!math::is_finite(value) || value < range.minimum_magnitude) {
            return false;
        }
    }
    return true;
}

} // namespace detail

// F_0(w), ..., F_nmax(w) for finite w >= 0 (BOY-EQ-001); values.size()
// becomes max_order + 1. Returns false, with the values unspecified, when a
// computed value is below t_min or not finite; the caller then reports
// numerical_failure. A negative or non-finite w, or a negative max_order, is a
// defect of the caller and throws internal_error ("Boys function: <detail>").
template <RealScalar Real>
[[nodiscard]] bool boys_function(int max_order, const Real& w, std::vector<Real>& values) {
    return detail::boys_function(max_order, w, values, nullptr);
}

} // namespace mahoqc::integrals

// The explicit instantiations of the library, declared so that users of this
// header do not instantiate the templates again.
#include "mahoqc/integrals/detail/boys_instances.hpp"

#endif

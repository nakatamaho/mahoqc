#ifndef MAHOQC_INTEGRALS_RANGE_HPP
#define MAHOQC_INTEGRALS_RANGE_HPP

// The range checks of docs/design/integrals.md, "Range of the scalar type".
//
// A checked quantity q is formed as a short sum of n_q terms, each term the
// product of a stored value and a factor (a single product or quotient is one
// term). The rule: q must be finite when it is formed, and if
// |q| < n_q t_min, every term must either have a factor that is exactly zero
// or have a computed magnitude of at least t_min. A violation is reported by
// throwing detail::RangeFailure with the name of the quantity; the caller that
// knows the shells of the block turns it into an Error of kind
// numerical_failure (docs/design/integrals.md, "Validation and errors").
//
// The check of a quantity costs a finiteness test and one comparison with a
// fixed threshold 2^32 t_min, above which |q| >= n_q t_min holds for every
// quantity of the module; only below it is n_q t_min formed and, when
// |q| < n_q t_min, are the terms inspected again.

#include "mahoqc/core/index.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/integrals/boys.hpp"

#include <cstdint>
#include <string_view>

namespace mahoqc::integrals {

// The names of the checked quantities in the messages of numerical_failure
// (docs/design/integrals.md, "Validation and errors").
enum class RangeQuantity {
    pair_quantity,
    boys_argument,
    boys_function,
    power_of_two_varpi,
    hermite_coefficient,
    hermite_coulomb_integral,
    primitive_integral,
    prefactor_cofactor,
    contracted_integral,
};

// "pair quantity", "Boys argument", "Boys function", "power of 2 varpi",
// "Hermite coefficient", "Hermite Coulomb integral", "primitive integral",
// "prefactor cofactor", "contracted integral".
std::string_view to_string(RangeQuantity quantity) noexcept;

namespace detail {

// Thrown by the evaluation when a range check fails. It is caught by the
// public functions of integrals.hpp (compute_integrals and the primitive
// integrals), which turn it into an Error; the detail block functions, used by
// the tests, let it pass.
struct RangeFailure {
    RangeQuantity quantity;
};

[[noreturn]] void throw_range_failure(RangeQuantity quantity);

// The thresholds of the checks for Real, formed once per type and run.
template <RealScalar Real> struct RangeContext {
    Real minimum;           // t_min
    Real safe;              // 2^32 t_min: a quantity at least this large passes
    Real negative_safe;     // -2^32 t_min
    Real cofactor_limit;    // 2^p
    Real negative_cofactor; // -2^p
};

// The largest number of terms of a checked quantity for which the fast test
// against `safe` is valid (the number of terms of the largest sum of the
// module, a sum over (2 * 24 + 1)^3 Hermite indices, is far below it).
inline constexpr std::int64_t max_checked_terms = std::int64_t{1} << 32;

template <RealScalar Real> RangeContext<Real> make_range_context() {
    const RangeThresholds<Real>& range = boys_constants<Real>().range;
    const Real scale = math::integer_power(Real(2), Index{32});
    const Real safe = range.minimum_magnitude * scale;
    return RangeContext<Real>{range.minimum_magnitude, safe, Real(-safe), range.cofactor_limit,
                              Real(-range.cofactor_limit)};
}

template <RealScalar Real> const RangeContext<Real>& range_context() {
    static const RangeContext<Real> context = make_range_context<Real>();
    return context;
}

// Whether a term with computed value `value` and factors `first` and `second`
// is admissible in a quantity below n_q t_min: a factor exactly zero, or a
// magnitude of at least t_min. A term that is an input value without factors
// is passed with both factors equal to the value itself.
template <RealScalar Real>
bool term_admissible(const Real& value, const Real& first, const Real& second) {
    if (first == 0 || second == 0) {
        return true;
    }
    const Real magnitude = math::abs(value);
    return magnitude >= range_context<Real>().minimum;
}

// The rule for a quantity q of `term_count` terms. `inspect_terms` is called
// only when |q| < n_q t_min; it receives a visitor `visit(value, first,
// second)` and calls it for every term, recomputed if necessary. Throws
// RangeFailure(name) when the rule is violated.
template <RealScalar Real, typename Inspect>
void check_quantity(const Real& q, std::int64_t term_count, RangeQuantity name,
                    Inspect&& inspect_terms) {
    if (!math::is_finite(q)) {
        throw_range_failure(name);
    }
    const RangeContext<Real>& context = range_context<Real>();
    if (q >= context.safe || q <= context.negative_safe) {
        return;
    }
    const Real count = math::from_integer<Real>(term_count);
    const Real bound = count * context.minimum;
    const Real magnitude = math::abs(q);
    if (magnitude >= bound) {
        return;
    }
    bool admissible = true;
    inspect_terms([&admissible](const Real& value, const Real& first, const Real& second) {
        if (!term_admissible(value, first, second)) {
            admissible = false;
        }
    });
    if (!admissible) {
        throw_range_failure(name);
    }
}

// A quantity of one term, the product or quotient `q` of `first` and `second`
// (for a quotient, `second` is the divisor, which is never zero here).
template <RealScalar Real>
void check_term(const Real& q, const Real& first, const Real& second, RangeQuantity name) {
    check_quantity(q, 1, name, [&](auto&& visit) { visit(q, first, second); });
}

// A quantity of two terms, each given with its factors.
template <RealScalar Real>
void check_two_terms(const Real& q, const Real& term1, const Real& first1, const Real& second1,
                     const Real& term2, const Real& first2, const Real& second2,
                     RangeQuantity name) {
    check_quantity(q, 2, name, [&](auto&& visit) {
        visit(term1, first1, second1);
        visit(term2, first2, second2);
    });
}

} // namespace detail

} // namespace mahoqc::integrals

#endif

// Tests of the Boys function (boys.hpp) for every enabled real type, as
// planned in docs/verification/integrals.md, "Boys function references":
//
//   - the values F_0(w), ..., F_nmax(w) for 0 <= nmax <= 30 on the grid of the
//     generator tools/reference/boys-test-values.py, whose references come
//     from mpmath.quad and mpmath.gammainc (and mpmath.erf for n = 0) and are
//     read from the data file named by the first argument
//     (modules/integrals/tests/data/boys-references.txt);
//   - the expected outcome of the range check: true where the reference
//     satisfies F_nmax >= t_min (1 + b), false where F_nmax < t_min (1 - b),
//     either in between, and returned values within the tolerance in every
//     case;
//   - the branch taken against the rule w >= max(2 nmax + 1, w_p), with w_p
//     computed here from the integer formula; the loop bound j <= floor(w) of
//     the asymptotic branch; the term counts k_e and J of every call within
//     the largest counts of the generator's emulation of the algorithm for the
//     type and top order, the largest counts equal to them, and those for
//     nmax <= 24 within the figures of docs/design/integrals.md, "Boys
//     function", "Cost";
//   - in builds with mpfr, the error of math::exp(-w) of each IEEE type
//     against MPFR on the same arguments, including arguments at which
//     exp(-w) is subnormal, against the assumptions of the design;
//   - the properties of BOY-EQ-015 (both bounds, and F_n <= L_n for w > 0)
//     and the monotonicity in n and in w;
//   - the thresholds w_p, 2^-(p+1), t_min, and 2^p, and the defects that
//     throw internal_error.
//
// Tolerance (algorithmic plus floating-point), from docs/design/integrals.md,
// "Error analysis", with eps_p = 2^-p and eps_E the assumed error of exp
// (4 eps_p for the C library, eps_p for MPFR), for the stored argument (no
// argument error):
//   series top order:      (3 k_e + 2) eps_p + eps_E + eps_p / 2;
//   asymptotic top order:  (4 nmax + 8) eps_p + ((3J + 3) eps_p + eps_E)/2 + 2 eps_p,
//                          plus 3 eps_p when exp(-w) is below the smallest
//                          normal number;
//   order n < nmax:        max(top, eps_E') + 3 (nmax - n) eps_p, with
//                          eps_E' = eps_E (+ eps_p when exp(-w) is below the
//                          smallest normal number).
// These are first-order bounds b; the comparison allows b / (1 - b), which
// covers the higher-order terms, plus 2 eps_p for the rounding of the
// reference to the type and of the product with it.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/integrals/boys.hpp"
#include "test_support.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace integrals = mahoqc::integrals;
namespace math = mahoqc::math;

// ---------------------------------------------------------------------------
// The reference data file (format: tools/reference/boys-test-values.py and
// docs/verification/integrals.md, "Implementation record").

constexpr int max_order = 30;
constexpr std::size_t value_count = max_order + 1;

// A point w = mantissa 2^exponent with F_0(w), ..., F_30(w) as decimal text.
struct ReferencePoint {
    std::string mantissa;
    int exponent = 0;
    std::array<std::string, value_count> values;
};

// The largest term counts of the emulated algorithm for one top order.
struct TermCounts {
    std::int64_t series_last_term = 0; // k_e
    std::int64_t asymptotic_terms = 0; // J
};

struct ReferenceData {
    std::map<std::string, std::vector<ReferencePoint>> tables;
    std::map<std::string, std::array<std::optional<TermCounts>, value_count>> terms;
};

std::string data_path;

std::int64_t parse_integer(const std::string& text) {
    std::int64_t value = 0;
    const char* const end = text.data() + text.size();
    const std::from_chars_result parsed = std::from_chars(text.data(), end, value);
    if (text.empty() || parsed.ec != std::errc{} || parsed.ptr != end) {
        throw std::runtime_error("not an integer: \"" + text + "\"");
    }
    return value;
}

ReferenceData read_reference_data() {
    std::ifstream stream(data_path);
    if (!stream) {
        throw std::runtime_error("cannot open " + data_path);
    }
    ReferenceData data;
    std::string line;
    std::int64_t line_number = 0;
    while (std::getline(stream, line)) {
        ++line_number;
        if (line.empty() || line.front() == '#') {
            continue;
        }
        std::istringstream fields(line);
        std::vector<std::string> words;
        for (std::string word; fields >> word;) {
            words.push_back(word);
        }
        const std::string where = data_path + ":" + std::to_string(line_number) + ": ";
        try {
            if (words.front() == "point" && words.size() == 4 + value_count) {
                ReferencePoint point;
                point.mantissa = words[2];
                // A nonnegative decimal integer of any length.
                if (point.mantissa.find_first_not_of("0123456789") != std::string::npos) {
                    throw std::runtime_error("not a mantissa: \"" + point.mantissa + "\"");
                }
                point.exponent = static_cast<int>(parse_integer(words[3]));
                std::copy(words.begin() + 4, words.end(), point.values.begin());
                data.tables[words[1]].push_back(std::move(point));
            } else if (words.front() == "terms" && words.size() == 5) {
                const std::int64_t order = parse_integer(words[2]);
                if (order < 0 || order > max_order) {
                    throw std::runtime_error("top order outside 0, ..., 30");
                }
                std::optional<TermCounts>& counts =
                    data.terms[words[1]][static_cast<std::size_t>(order)];
                if (counts.has_value()) {
                    throw std::runtime_error("repeated term counts");
                }
                counts = TermCounts{parse_integer(words[3]), parse_integer(words[4])};
            } else {
                throw std::runtime_error("unknown line");
            }
        } catch (const std::runtime_error& error) {
            throw std::runtime_error(where + error.what());
        }
    }
    return data;
}

const ReferenceData& reference_data() {
    static const ReferenceData data = read_reference_data();
    return data;
}

// The points of a table, which must exist and be nonempty.
const std::vector<ReferencePoint>& table(const std::string& name) {
    const auto found = reference_data().tables.find(name);
    if (found == reference_data().tables.end() || found->second.empty()) {
        throw std::runtime_error(data_path + " has no table \"" + name + "\"");
    }
    return found->second;
}

template <RealScalar Real> Real point_argument(const ReferencePoint& point) {
    // Exact: the mantissa has at most p bits and the scaling is by a power of two
    // within the normal range of every type that uses the table.
    const Real mantissa = mahoqc::parse_decimal<Real>(point.mantissa);
    const Real scale = math::integer_power(Real(2), Index{point.exponent});
    return mantissa * scale;
}

// ---------------------------------------------------------------------------
// The tolerance.

template <RealScalar Real> Real unit_roundoff() { return scalar_traits<Real>::epsilon() / Real(2); }

template <RealScalar Real> constexpr bool is_mpfr() { return scalar_traits<Real>::name == "mpfr"; }

// The decimal exponent of a number in scientific notation, "d.ddde-NN".
int decimal_exponent(std::string_view text) {
    const std::size_t e = text.find_first_of("eE");
    if (e == std::string_view::npos) {
        // No exponent: a number of the form d.ddd.
        return 0;
    }
    int exponent = 0;
    std::string_view digits = text.substr(e + 1);
    if (!digits.empty() && digits.front() == '+') {
        digits.remove_prefix(1);
    }
    std::from_chars(digits.data(), digits.data() + digits.size(), exponent);
    return exponent;
}

// The design's first-order bounds of one call with top order nmax, and the
// comparison allowance b / (1 - b) + 2 eps_p. The parts that do not depend on
// the order n are evaluated once per call.
template <RealScalar Real> struct CallBounds {
    int top_order = 0;
    Real u;
    Real two_u;
    Real top;  // the bound of order nmax
    Real base; // max(top, eps_E'), the base of the orders n < nmax

    // The bound of order n.
    Real order(int n) const {
        if (n == top_order) {
            return top;
        }
        return base + Real(3 * (top_order - n)) * u;
    }

    // The allowed relative error for the bound b.
    Real allowed(const Real& bound) const { return bound / (Real(1) - bound) + two_u; }
};

template <RealScalar Real>
CallBounds<Real> call_bounds(const integrals::detail::BoysTrace& trace, int top_order) {
    CallBounds<Real> bounds;
    bounds.top_order = top_order;
    const Real u = unit_roundoff<Real>();
    bounds.u = u;
    bounds.two_u = Real(2) * u;
    const Real exponential_error = is_mpfr<Real>() ? u : Real(4) * u;
    Real top;
    if (trace.asymptotic) {
        const Real terms = math::from_integer<Real>(trace.asymptotic_terms);
        const Real rounding = Real(Real(3) * terms + Real(3)) * u;
        top = Real(4 * top_order + 8) * u + Real(rounding + exponential_error) / Real(2) +
              Real(2) * u;
        if (trace.exponential_subnormal) {
            top = top + Real(3) * u;
        }
    } else {
        const Real last = math::from_integer<Real>(trace.series_last_term);
        top = Real(Real(3) * last + Real(2)) * u + exponential_error + u / Real(2);
    }
    Real exponential = exponential_error;
    if (trace.exponential_subnormal) {
        exponential = exponential + u;
    }
    bounds.base = math::max(top, exponential);
    bounds.top = top;
    return bounds;
}

// ---------------------------------------------------------------------------
// Branch and term counts.

// w_p = ceil(((p + 3) * 6932 + 14300) / 20000) of docs/design/integrals.md,
// "Boys function", computed here in integers, independently of the library.
std::int64_t expected_asymptotic_minimum_argument(std::int64_t p) {
    const std::int64_t numerator = (p + 3) * 6932 + 14300;
    return (numerator + 20000 - 1) / 20000;
}

// The rule of the design: the asymptotic branch for w >= max(2 nmax + 1, w_p).
template <RealScalar Real> bool expected_asymptotic(const Real& w, int top_order) {
    const std::int64_t wp = expected_asymptotic_minimum_argument(scalar_traits<Real>::precision());
    const std::int64_t switching = std::max<std::int64_t>(2 * std::int64_t{top_order} + 1, wp);
    return w >= math::from_integer<Real>(switching);
}

// The name of the type in the "terms" lines.
template <RealScalar Real> std::string terms_type() {
    if constexpr (is_mpfr<Real>()) {
        return "mpfr-" + std::to_string(scalar_traits<Real>::precision());
    } else {
        return std::string(scalar_traits<Real>::name);
    }
}

// The design's figures of the term counts for nmax <= 24 ("Cost"), by p.
struct CostFigures {
    long precision;
    std::int64_t series_last_term; // k_e
    std::int64_t asymptotic_terms; // J
};
constexpr std::array<CostFigures, 4> cost_figures{
    {{24, 73, 24}, {53, 93, 24}, {113, 142, 44}, {256, 321, 85}}};

template <RealScalar Real> struct Statistics {
    std::int64_t points = 0;
    std::int64_t returned_false = 0;
    std::int64_t asymptotic = 0;
    std::array<TermCounts, value_count> largest{}; // per top order
    Real largest_error_in_bounds = Real(0);        // |error| / allowed, largest
};

// ---------------------------------------------------------------------------
// The checks of one argument.

// The decimal exponent of t_min. Formatted once per process: for mpfr, t_min
// lies near the bottom of the exponent range and its decimal text is costly.
template <RealScalar Real> int range_minimum_decimal_exponent() {
    static const int exponent =
        decimal_exponent(mahoqc::format_decimal(integrals::range_thresholds<Real>().minimum_magnitude));
    return exponent;
}

// The call of top order 30 at one argument, kept by check_point for the
// properties (check_properties), which would otherwise repeat it.
template <RealScalar Real> struct TopCall {
    bool in_range = false;
    std::vector<Real> values;
    integrals::detail::BoysTrace trace;
};

// One argument with its references F_0(w), ..., F_30(w). Returns the call of
// top order 30.
template <RealScalar Real>
TopCall<Real> check_point(const Real& w, const std::array<std::string, value_count>& references,
                          const std::array<std::optional<TermCounts>, value_count>& term_limits,
                          Statistics<Real>& statistics, const std::string& label) {
    const integrals::RangeThresholds<Real> range = integrals::range_thresholds<Real>();
    const int minimum_exponent = range_minimum_decimal_exponent<Real>();
    // The references in Real, or no value when below t_min / 10; converted
    // once per argument, not once per top order.
    std::array<std::optional<Real>, value_count> reference_values;
    for (std::size_t order = 0; order < value_count; ++order) {
        const std::string& text = references[order];
        if (text != "0" && decimal_exponent(text) > minimum_exponent - 2) {
            reference_values[order] = mahoqc::parse_decimal<Real>(text);
        }
    }
    const auto reference_value = [&](int order) -> const std::optional<Real>& {
        return reference_values[static_cast<std::size_t>(order)];
    };
    TopCall<Real> top_call;
    std::vector<Real> values;
    for (int top_order = 0; top_order <= max_order; ++top_order) {
        const std::size_t top_index = static_cast<std::size_t>(top_order);
        integrals::detail::BoysTrace trace;
        const bool in_range = integrals::detail::boys_function(top_order, w, values, &trace);
        ++statistics.points;
        const CallBounds<Real> bounds = call_bounds<Real>(trace, top_order);
        const Real top_bound = bounds.top;
        const std::optional<Real>& top = reference_value(top_order);
        const Real upper_limit = range.minimum_magnitude * Real(Real(1) + top_bound);
        const Real lower_limit = range.minimum_magnitude * Real(Real(1) - top_bound);
        const bool must_pass = top.has_value() && *top >= upper_limit;
        const bool must_fail = !top.has_value() || *top < lower_limit;
        bool passed = values.size() == top_index + 1;
        if (must_pass && !in_range) {
            passed = false;
        }
        if (must_fail && in_range) {
            passed = false;
        }
        if (!in_range) {
            ++statistics.returned_false;
        } else {
            for (int order = 0; order <= top_order; ++order) {
                const std::optional<Real>& expected = reference_value(order);
                if (!expected.has_value()) {
                    passed = false;
                    break;
                }
                const Real allowed =
                    bounds.allowed(bounds.order(order)) * *expected;
                const Real error =
                    math::abs(Real(values[static_cast<std::size_t>(order)] - *expected));
                if (!(error <= allowed)) {
                    passed = false;
                    std::cerr << "    " << label << ", nmax " << top_order << ", n " << order
                              << ": "
                              << mahoqc::format_decimal(values[static_cast<std::size_t>(order)])
                              << " against " << references[static_cast<std::size_t>(order)] << "\n";
                } else if (allowed > Real(0)) {
                    const Real ratio = error / allowed;
                    statistics.largest_error_in_bounds =
                        math::max(statistics.largest_error_in_bounds, ratio);
                }
            }
        }
        // The branch follows the rule of the design.
        if (trace.asymptotic != expected_asymptotic(w, top_order)) {
            passed = false;
            std::cerr << "    " << label << ", nmax " << top_order << ": the "
                      << (trace.asymptotic ? "asymptotic" : "series") << " branch was taken\n";
        }
        // The term counts stay within those of the emulated algorithm.
        const std::optional<TermCounts>& limits = term_limits[top_index];
        TermCounts& largest = statistics.largest[top_index];
        if (trace.asymptotic) {
            ++statistics.asymptotic;
            // The loop bound j <= floor(w), that is j <= w for an integer j.
            if (math::from_integer<Real>(trace.asymptotic_index) > w) {
                passed = false;
            }
            if (!limits.has_value() || trace.asymptotic_terms > limits->asymptotic_terms) {
                passed = false;
                std::cerr << "    " << label << ", nmax " << top_order << ": J "
                          << trace.asymptotic_terms << " above the generator's largest\n";
            }
            largest.asymptotic_terms = std::max(largest.asymptotic_terms, trace.asymptotic_terms);
        } else {
            if (!limits.has_value() || trace.series_last_term > limits->series_last_term) {
                passed = false;
                std::cerr << "    " << label << ", nmax " << top_order << ": k_e "
                          << trace.series_last_term << " above the generator's largest\n";
            }
            largest.series_last_term = std::max(largest.series_last_term, trace.series_last_term);
        }
        if (!passed) {
            std::cerr << "    failed at " << label << ", nmax " << top_order << " (returned "
                      << (in_range ? "true" : "false") << ")\n";
        }
        MAHOQC_CHECK(passed);
        if (top_order == max_order) {
            top_call.in_range = in_range;
            top_call.values = values;
            top_call.trace = trace;
        }
    }
    return top_call;
}

// BOY-EQ-015 and the monotonicity in n on the computed values of nmax = 30,
// within twice the tolerance of the orders involved, and in w between
// consecutive points of a table. The upper bound L_n of BOY-EQ-015 (w > 0) is
// computed here with at most 2n + 4 roundings, which the slack also allows.
// The values are those of the call of top order 30 made by check_point.
template <RealScalar Real>
void check_properties(const Real& w, const TopCall<Real>& call, std::vector<Real>& previous,
                      bool& have_previous, const std::string& label) {
    if (!call.in_range) {
        have_previous = false;
        return;
    }
    const std::vector<Real>& values = call.values;
    const CallBounds<Real> bounds = call_bounds<Real>(call.trace, max_order);
    const Real u = unit_roundoff<Real>();
    const Real exponential = math::exp(Real(-w));
    const Real two_w = Real(2) * w;
    Real leading = Real(0);
    if (w > Real(0)) {
        const Real quotient = math::pi<Real>() / w;
        leading = math::sqrt(quotient) / Real(2);
    }
    bool passed = true;
    for (int order = 0; order <= max_order; ++order) {
        const Real value = values[static_cast<std::size_t>(order)];
        const Real slack = Real(Real(1) + Real(2) * bounds.allowed(bounds.order(order)));
        const Real denominator = math::from_integer<Real>(2 * order + 1);
        const Real upper = Real(1) / denominator;
        const Real lower = exponential / denominator;
        passed = passed && value <= Real(upper * slack) && Real(value * slack) >= lower;
        if (w > Real(0)) {
            if (order > 0) {
                const Real factor = math::from_integer<Real>(2 * order - 1) / two_w;
                leading = leading * factor;
            }
            const Real leading_slack = Real(slack + Real(2 * order + 5) * u);
            const bool below = value <= Real(leading * leading_slack);
            if (!below) {
                std::cerr << "    F_" << order << " above L_" << order << " at " << label << "\n";
            }
            passed = passed && below;
        }
        if (order < max_order) {
            passed = passed && values[static_cast<std::size_t>(order) + 1] <= Real(value * slack);
        }
        if (have_previous) {
            passed = passed && value <= Real(previous[static_cast<std::size_t>(order)] * slack);
        }
    }
    if (!passed) {
        std::cerr << "    properties fail at " << label << "\n";
    }
    MAHOQC_CHECK(passed);
    previous = values;
    have_previous = true;
}

// Every point of a table: the values, the range check, the branch and term
// counts, and the properties.
template <RealScalar Real>
void check_table(const std::string& name, Statistics<Real>& statistics,
                 std::vector<Real>& arguments) {
    const auto found = reference_data().terms.find(terms_type<Real>());
    if (found == reference_data().terms.end()) {
        throw std::runtime_error(data_path + " has no term counts for " + terms_type<Real>());
    }
    const std::vector<ReferencePoint>& points = table(name);
    std::vector<Real> previous;
    bool have_previous = false;
    for (std::size_t index = 0; index < points.size(); ++index) {
        const Real w = point_argument<Real>(points[index]);
        const std::string label =
            name + "[" + std::to_string(index) + "] w = " + mahoqc::format_decimal(w);
        const TopCall<Real> top_call =
            check_point(w, points[index].values, found->second, statistics, label);
        check_properties(w, top_call, previous, have_previous, label);
        arguments.push_back(w);
    }
}

template <RealScalar Real> void report(const Statistics<Real>& statistics) {
    std::int64_t largest_series = 0;
    std::int64_t largest_asymptotic = 0;
    for (std::size_t order = 0; order <= 24; ++order) {
        largest_series = std::max(largest_series, statistics.largest[order].series_last_term);
        largest_asymptotic = std::max(largest_asymptotic, statistics.largest[order].asymptotic_terms);
    }
    std::cerr << scalar_traits<Real>::name << ": " << statistics.points << " calls, "
              << statistics.returned_false << " out of range, " << statistics.asymptotic
              << " asymptotic; for nmax <= 24 largest k_e " << largest_series << ", largest J "
              << largest_asymptotic << "; largest error / tolerance "
              << mahoqc::format_decimal(statistics.largest_error_in_bounds) << "\n";
    for (const CostFigures& figures : cost_figures) {
        if (figures.precision == scalar_traits<Real>::precision()) {
            MAHOQC_CHECK(largest_series <= figures.series_last_term);
            MAHOQC_CHECK(largest_asymptotic <= figures.asymptotic_terms);
        }
    }
    // The largest counts over the points equal those of the emulation, which
    // ran on the same points: no top order takes fewer terms than emulated.
    const auto& limits = reference_data().terms.at(terms_type<Real>());
    for (std::size_t order = 0; order < value_count; ++order) {
        const bool equal =
            limits[order].has_value() &&
            limits[order]->series_last_term == statistics.largest[order].series_last_term &&
            limits[order]->asymptotic_terms == statistics.largest[order].asymptotic_terms;
        if (!equal) {
            std::cerr << "    nmax " << order << ": largest k_e "
                      << statistics.largest[order].series_last_term << ", J "
                      << statistics.largest[order].asymptotic_terms
                      << " differ from the generator's\n";
        }
        MAHOQC_CHECK(equal);
    }
}

// The error of math::exp(-w) of an IEEE type against MPFR at the precision of
// the process (256 bits): at most 4 eps_p relative where the result is a
// normal number, and 4 eps_p t_min absolute below (docs/design/integrals.md,
// "Error analysis"). The arguments include, for each IEEE type, points at
// which exp(-w) is subnormal and not zero.
template <RealScalar Real, RealScalar Precise>
void measure_exponential(const std::vector<Real>& arguments) {
    const Real u = unit_roundoff<Real>();
    const Precise four_u = math::convert<Precise>(Real(Real(4) * u));
    const Precise smallest = math::convert<Precise>(scalar_traits<Real>::smallest_normal());
    Precise largest_relative = Precise(0);
    Precise largest_absolute = Precise(0);
    std::int64_t subnormal_results = 0;
    for (const Real& w : arguments) {
        const Real computed = math::exp(Real(-w));
        const Precise exact = math::exp(Precise(-math::convert<Precise>(w)));
        const Precise difference = math::abs(Precise(math::convert<Precise>(computed) - exact));
        bool passed = true;
        if (exact >= smallest) {
            passed = difference <= Precise(four_u * exact);
            const Precise relative = difference / exact;
            largest_relative = math::max(largest_relative, relative);
        } else {
            passed = difference <= Precise(four_u * smallest);
            largest_absolute = math::max(largest_absolute, difference);
            if (computed > Real(0)) {
                ++subnormal_results;
            }
        }
        if (!passed) {
            std::cerr << "    exp(-w) of " << scalar_traits<Real>::name
                      << " at w = " << mahoqc::format_decimal(w) << ": "
                      << mahoqc::format_decimal(computed) << " against "
                      << mahoqc::format_decimal(exact) << "\n";
        }
        MAHOQC_CHECK(passed);
    }
    // The per-type points of the generator put at least 16 results there.
    MAHOQC_CHECK(subnormal_results >= 16);
    const Precise in_units = largest_relative / math::convert<Precise>(u);
    const Precise absolute_in_units = largest_absolute / Precise(math::convert<Precise>(u) * smallest);
    std::cerr << scalar_traits<Real>::name << ": largest relative error of exp(-w) where normal: "
              << mahoqc::format_decimal(math::convert<Real>(in_units))
              << " eps_p; largest absolute error where subnormal: "
              << mahoqc::format_decimal(math::convert<Real>(absolute_in_units)) << " eps_p t_min ("
              << subnormal_results << " subnormal results)\n";
}

// The references for Real: the tables of the generator, and for the IEEE types
// the measurement of exp on the same arguments.
template <RealScalar Real> void test_references() {
    Statistics<Real> statistics;
    std::vector<Real> arguments;
    if constexpr (is_mpfr<Real>()) {
        if (scalar_traits<Real>::precision() != 256) {
            std::cerr << "The mpfr references are for 256 bits; skipped at "
                      << scalar_traits<Real>::precision() << " bits\n";
            return;
        }
        check_table<Real>("mpfr-grid", statistics, arguments);
        check_table<Real>("mpfr", statistics, arguments);
    } else {
        check_table<Real>("shared", statistics, arguments);
        if constexpr (scalar_traits<Real>::name == "binary32") {
            check_table<Real>("binary32-extension", statistics, arguments);
        }
        check_table<Real>(std::string(scalar_traits<Real>::name), statistics, arguments);
#if defined(MAHOQC_ENABLE_MPFR)
        measure_exponential<Real, mahoqc::MultiPrecision>(arguments);
#else
        std::cerr << "Without mpfr the error of exp of " << scalar_traits<Real>::name
                  << " is not measured\n";
#endif
    }
    report(statistics);
}

// The thresholds of docs/design/integrals.md, "Boys function" and "Range of
// the scalar type", checked by repeated doubling, which does not use
// integer_power; and the binary64 values of the output example of
// "Output document".
template <RealScalar Real> void test_thresholds() {
    const long p = scalar_traits<Real>::precision();
    const integrals::BoysThresholds<Real> boys = integrals::boys_thresholds<Real>();
    const integrals::RangeThresholds<Real> range = integrals::range_thresholds<Real>();
    MAHOQC_CHECK(boys.asymptotic_minimum_argument ==
                 integrals::boys_asymptotic_minimum_argument(p));
    Real scaled = boys.series_relative_tolerance;
    Real power = Real(1);
    for (long step = 0; step < p + 1; ++step) {
        scaled = scaled * Real(2);
    }
    for (long step = 0; step < p; ++step) {
        power = power * Real(2);
    }
    MAHOQC_CHECK(scaled == Real(1));
    MAHOQC_CHECK(range.cofactor_limit == power);
    if constexpr (is_mpfr<Real>()) {
        MAHOQC_CHECK(range.minimum_magnitude ==
                     Real(scalar_traits<Real>::smallest_normal() * power));
    } else {
        MAHOQC_CHECK(range.minimum_magnitude == scalar_traits<Real>::smallest_normal());
    }
    if constexpr (scalar_traits<Real>::name == "binary64") {
        MAHOQC_CHECK(boys.asymptotic_minimum_argument == 21);
        MAHOQC_CHECK(mahoqc::format_decimal(boys.series_relative_tolerance) ==
                     "5.551115123125783e-17");
        MAHOQC_CHECK(mahoqc::format_decimal(range.minimum_magnitude) == "2.2250738585072014e-308");
        MAHOQC_CHECK(mahoqc::format_decimal(range.cofactor_limit) == "9.007199254740992e+15");
    }
}

// w_p for the precisions of the design's table: 11, 21, 41, 91, 357.
void test_asymptotic_minimum_argument() {
    MAHOQC_CHECK(integrals::boys_asymptotic_minimum_argument(24) == 11);
    MAHOQC_CHECK(integrals::boys_asymptotic_minimum_argument(53) == 21);
    MAHOQC_CHECK(integrals::boys_asymptotic_minimum_argument(113) == 41);
    MAHOQC_CHECK(integrals::boys_asymptotic_minimum_argument(256) == 91);
    MAHOQC_CHECK(integrals::boys_asymptotic_minimum_argument(1024) == 357);
    MAHOQC_CHECK_THROWS(integrals::boys_asymptotic_minimum_argument(0), ErrorKind::internal_error);
}

// F_n(0) = 1/(2n + 1) rounded once (BOY-EQ-002): the series stops at k = 1
// and the recursion adds exp(0) = 1 to 2w F = 0.
template <RealScalar Real> void test_zero_argument() {
    for (int top_order = 0; top_order <= max_order; ++top_order) {
        std::vector<Real> values;
        integrals::detail::BoysTrace trace;
        MAHOQC_CHECK(integrals::detail::boys_function(top_order, Real(0), values, &trace));
        MAHOQC_CHECK(!trace.asymptotic && trace.series_last_term == 1);
        for (int order = 0; order <= top_order; ++order) {
            const Real expected = Real(1) / math::from_integer<Real>(2 * order + 1);
            MAHOQC_CHECK(values[static_cast<std::size_t>(order)] == expected);
        }
        // The public function returns the same values.
        std::vector<Real> public_values;
        MAHOQC_CHECK(integrals::boys_function(top_order, Real(0), public_values));
        MAHOQC_CHECK(public_values == values);
    }
}

// Defects of the caller: internal_error with the message of
// docs/design/integrals.md, "Validation and errors".
template <RealScalar Real> void test_defects() {
    std::vector<Real> values;
    const Real infinity = Real(scalar_traits<Real>::largest() * Real(2));
    const Real not_a_number = Real(infinity - infinity);
    const std::string message = "Boys function: the argument is negative or not finite";
    MAHOQC_CHECK_ERROR(integrals::boys_function(3, Real(-1), values), ErrorKind::internal_error, "",
                       message);
    MAHOQC_CHECK_ERROR(integrals::boys_function(3, infinity, values), ErrorKind::internal_error, "",
                       message);
    MAHOQC_CHECK_ERROR(integrals::boys_function(3, not_a_number, values), ErrorKind::internal_error,
                       "", message);
    MAHOQC_CHECK_ERROR(integrals::boys_function(-1, Real(1), values), ErrorKind::internal_error, "",
                       "Boys function: negative top order -1");
    // The largest finite argument: F_0 stays in range for binary32
    // (docs/design/integrals.md, "Error analysis") and the call returns.
    const bool in_range = integrals::boys_function(0, scalar_traits<Real>::largest(), values);
    MAHOQC_CHECK(values.size() == 1);
    if constexpr (scalar_traits<Real>::name == "binary32") {
        MAHOQC_CHECK(in_range);
    }
    static_cast<void>(in_range);
}

} // namespace

// Usage: integrals_test_boys <reference data file> [--mpfr-precision <bits>].
int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0]
                  << " <reference data file> [--mpfr-precision <bits>]\n";
        return 2;
    }
    data_path = argv[1];
    argv[1] = argv[0];
    return mahoqc::test::run(argc - 1, argv + 1, [] {
        test_asymptotic_minimum_argument();
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_thresholds<Real>();
            test_zero_argument<Real>();
            test_defects<Real>();
            test_references<Real>();
        });
    });
}

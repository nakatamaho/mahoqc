// Tests of the Slater functions (STO-EQ-001, STO-EQ-002) and their overlap integrals (STO-EQ-003 to
// STO-EQ-009) for every enabled real type, as planned in docs/verification/nddo.md, "Oracles for the code".
// The argument is the data file of tools/reference/slater-overlap-test-values.py, a quadrature in
// spherical coordinates with 90 digits.
//
// Limits (docs/verification/nddo.md, "Limits"), with eps the spacing at one: 200 eps, absolute, for an
// integral, and for the sum before the cutoff 200 eps relative to the sum of the absolute values of its
// terms, which for ss and xx is the integral itself. The largest error is printed in units of eps.

#include "../src/slater_sum.hpp"
#include "mahoqc/integrals/slater_overlap.hpp"
#include "test_support.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::basis::SlaterShell;
using mahoqc::integrals::local_slater_overlap;
using mahoqc::integrals::slater_overlap;
using mahoqc::integrals::SlaterKind;
namespace math = mahoqc::math;
namespace detail = mahoqc::integrals::detail;

constexpr std::array<SlaterKind, 5> kinds{SlaterKind::ss, SlaterKind::sz, SlaterKind::zs, SlaterKind::zz,
                                          SlaterKind::xx};

struct PairLine {
    int n_a = 0, n_b = 0;
    std::string zeta_a, zeta_b, distance;
    std::array<std::string, 5> values;
};
struct FunctionLine {
    int n = 0, l = 0;
    std::string zeta;
    std::array<std::string, 3> point;
    std::vector<std::string> values;
};
struct Data {
    std::vector<PairLine> pairs;
    std::vector<FunctionLine> functions;
};

Data read(const std::string& path) {
    std::ifstream file(path);
    Data data;
    for (std::string line; std::getline(file, line);) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        std::istringstream fields(line);
        std::string word;
        fields >> word;
        if (word == "pair") {
            PairLine p;
            fields >> p.n_a >> p.zeta_a >> p.n_b >> p.zeta_b >> p.distance;
            for (std::string& value : p.values) {
                fields >> value;
            }
            if (!fields) {
                throw std::runtime_error("malformed line: " + line);
            }
            data.pairs.push_back(p);
        } else {
            FunctionLine f;
            fields >> f.n >> f.l >> f.zeta >> f.point[0] >> f.point[1] >> f.point[2];
            while (fields >> word) {
                f.values.push_back(word);
            }
            data.functions.push_back(f);
        }
    }
    if (data.pairs.size() < 60 || data.functions.size() < 7) {
        throw std::runtime_error("the reference file " + path + " is missing or too short");
    }
    return data;
}

template <RealScalar Real> Real number(const std::string& text) {
    return mahoqc::parse_decimal<Real>(text);
}

// The value of a reference times a power of two. The powers of ten and of two are applied in turn, so
// that only the result may leave the range of the type, downwards to zero.
template <RealScalar Real> Real reference(const std::string& text, std::int64_t power_of_two) {
    const std::size_t e = text.find('e');
    Real result = number<Real>(text.substr(0, e));
    for (int ten = std::stoi(text.substr(e + 1)); ten < 0; ++ten) {
        result = result / Real(10);
        const std::int64_t step = std::min<std::int64_t>(power_of_two, 3);
        result = result * math::integer_power(Real(2), Index{step});
        power_of_two -= step;
    }
    return result * math::integer_power(Real(2), Index{power_of_two});
}

template <RealScalar Real> Real limit() { return Real(200) * scalar_traits<Real>::epsilon(); }

// The square of the spacing at one.
template <RealScalar Real> Real cutoff() {
    return scalar_traits<Real>::epsilon() * scalar_traits<Real>::epsilon();
}

template <RealScalar Real> struct Arguments {
    Real zeta_a, zeta_b, distance;
    explicit Arguments(const PairLine& p)
        : zeta_a(number<Real>(p.zeta_a)), zeta_b(number<Real>(p.zeta_b)),
          distance(number<Real>(p.distance)) {}
};

// The values against the quadrature, the exchange of the two atoms, and the sum before the cutoff.
template <RealScalar Real> void references(const Data& data, std::size_t first) {
    const Real epsilon = scalar_traits<Real>::epsilon();
    Real worst = Real(0);
    Real worst_relative = Real(0);
    std::string where, where_relative;
    int zeros = 0;
    int small = 0;
    for (std::size_t row = first; row < data.pairs.size(); row += 2) {
        const PairLine& p = data.pairs[row];
        const Arguments<Real> x(p);
        for (std::size_t i = 0; i < 5; ++i) {
            if (p.values[i] == "-") {
                continue;
            }
            const Real expected = reference<Real>(p.values[i], 0);
            const Real value = local_slater_overlap(kinds[i], p.n_a, x.zeta_a, p.n_b, x.zeta_b, x.distance);
            const std::string name = std::to_string(p.n_a) + " " + p.zeta_a + " " + std::to_string(p.n_b) + " " +
                                     p.zeta_b + " " + p.distance + " kind " + std::to_string(i);
            const Real error = math::abs(Real(value - expected));
            MAHOQC_CHECK(error <= limit<Real>());
            if (error > worst) {
                worst = error;
                where = name;
            }
            zeros += value == Real(0) ? 1 : 0;
            // s z on A, B is - z s on B, A, since z is turned round.
            const SlaterKind exchanged = kinds[i] == SlaterKind::sz   ? SlaterKind::zs
                                         : kinds[i] == SlaterKind::zs ? SlaterKind::sz
                                                                      : kinds[i];
            const Real other = local_slater_overlap(exchanged, p.n_b, x.zeta_b, p.n_a, x.zeta_a, x.distance);
            const Real sign = exchanged == kinds[i] ? Real(1) : Real(-1);
            MAHOQC_CHECK(math::abs(Real(other * sign - value)) <= limit<Real>());

            const auto sum = detail::slater_sum(kinds[i], p.n_a, x.zeta_a, p.n_b, x.zeta_b, x.distance);
            const auto bound = detail::slater_bound(kinds[i], p.n_a, x.zeta_a, p.n_b, x.zeta_b, x.distance);
            // In units of 2^(exponent of the sum of absolute values): in the range of every type.
            const std::int64_t unit = sum.absolute.exponent;
            const Real absolute = sum.absolute.mantissa;
            const Real shifted = detail::to_real(detail::Scaled<Real>{sum.magnitude.mantissa,
                                                                      sum.magnitude.exponent - unit});
            const Real signed_sum = sum.negative ? Real(-shifted) : shifted;
            const Real scaled_reference = reference<Real>(p.values[i], -unit);
            const Real relative = math::abs(Real(signed_sum - scaled_reference)) / absolute;
            MAHOQC_CHECK(relative <= limit<Real>());
            if (relative > worst_relative) {
                worst_relative = relative;
                where_relative = name;
            }
            // The bound is one, and never below the sum of the absolute values (rounding apart).
            const Real bound_shifted = detail::to_real(detail::Scaled<Real>{bound.mantissa, bound.exponent - unit});
            MAHOQC_CHECK(bound_shifted >= absolute * (Real(1) - limit<Real>()));
            // STO-EQ-008, for the sum of the absolute values.
            const Real most = i == 3 ? Real(3) : (i == 1 || i == 2) ? math::sqrt(Real(3)) : Real(1);
            MAHOQC_CHECK(detail::to_real(sum.absolute) <= most * (Real(1) + limit<Real>()));
            // Zero only where the integral is below the square of the spacing.
            if (value == Real(0)) {
                MAHOQC_CHECK(math::abs(expected) < cutoff<Real>());
                ++small;
            }
        }
    }
    std::cerr << "  " << mahoqc::test::state().type_name << ": largest error "
              << mahoqc::format_decimal(Real(worst / epsilon)) << " eps at " << where << "; relative "
              << mahoqc::format_decimal(Real(worst_relative / epsilon)) << " eps at " << where_relative << "; "
              << zeros << " zeros\n";
    // Both halves contain cutoff cases in the narrow types.
    MAHOQC_CHECK(small == zeros && (scalar_traits<Real>::precision() > 53 || zeros > 0));
}

template <RealScalar Real> void functions(const Data& data) {
    for (const FunctionLine& f : data.functions) {
        const auto values = mahoqc::basis::slater_functions(
            SlaterShell<Real>{f.n, f.l, number<Real>(f.zeta)},
            {number<Real>(f.point[0]), number<Real>(f.point[1]), number<Real>(f.point[2])});
        MAHOQC_CHECK(values.size() == f.values.size());
        for (std::size_t i = 0; i < values.size(); ++i) {
            const Real expected = number<Real>(f.values[i]);
            MAHOQC_CHECK(math::abs(Real(values[i] - expected)) <= limit<Real>() * math::abs(expected));
        }
    }
    // Far away the value is zero and not the product of zero and infinity.
    const Real far = scalar_traits<Real>::largest() / Real(16);
    for (const int n : {1, 6}) {
        MAHOQC_CHECK(mahoqc::basis::slater_functions(SlaterShell<Real>{n, 0, Real(1)}, {far, far, far})[0] ==
                     Real(0));
    }
}

// Functions whose normalization or exponential leaves the range of the type while the value does not:
// with zeta r = y the 1s function is zeta^(3/2) exp(-y) / sqrt(pi), and 2p on its axis y times that.
template <RealScalar Real> void functions_far_out() {
    const auto check = [](const Real& zeta, int y, const Real& expected) {
        const Real r = Real(y) / zeta;
        MAHOQC_CHECK(expected > Real(0));
        const Real s = mahoqc::basis::slater_functions(SlaterShell<Real>{1, 0, zeta}, {r, Real(0), Real(0)})[0];
        MAHOQC_CHECK(math::abs(Real(s - expected)) <= limit<Real>() * expected);
        const std::vector<Real> p =
            mahoqc::basis::slater_functions(SlaterShell<Real>{2, 1, zeta}, {Real(0), Real(0), Real(-r)});
        const Real on_axis = Real(-y) * expected;
        MAHOQC_CHECK(p[0] == Real(0) && p[1] == Real(0));
        MAHOQC_CHECK(math::abs(Real(p[2] - on_axis)) <= limit<Real>() * math::abs(on_axis));
    };
    // exp(-y) / sqrt(pi), by mpmath, and zeta = 2^(2m).
    const std::string at_110 = "9.52866490352736945040396016084562896786934739978542898305739686683963547751206583964787642e-49";
    const std::string at_760 = "4.87100771216306180093079538914615878055587554210854181610964377723033233892979004164162314e-331";
    for (const int m : {33, 43}) {
        check(math::integer_power(Real(2), Index{2 * m}), 110, reference<Real>(at_110, 3 * m));
    }
    if (scalar_traits<Real>::precision() >= 53) {
        for (const int m : {170, 350}) {
            check(math::integer_power(Real(2), Index{2 * m}), 760, reference<Real>(at_760, 3 * m));
        }
    }
    // zeta = 1e20 and 1e26, which are not exact: 1e30 and 1e39 times the value above.
    check(number<Real>("1e20"), 110, number<Real>("9.52866490352736945040396016084562896786934739978542898305739686683963547751206583964787642e-19"));
    check(number<Real>("1e26"), 110, number<Real>("9.52866490352736945040396016084562896786934739978542898305739686683963547751206583964787642e-10"));
    // No product of zero and infinity where zeta r itself leaves the range.
    const Real large = scalar_traits<Real>::largest() / Real(8);
    for (int n = 1; n <= 6; ++n) {
        for (int l = 0; l < std::min(n, 2); ++l) {
            for (const Real& value : mahoqc::basis::slater_functions(SlaterShell<Real>{n, l, large}, {large, Real(1), large})) {
                MAHOQC_CHECK(value == Real(0));
            }
        }
    }
    // 2p at three times the least number: zeta^(5/2) z / sqrt(pi) with the exponential equal to one.
    const Real least = math::adjacent(Real(0), true);
    const std::int64_t e = -mahoqc::scaled::make_scaled(least).exponent;
    const std::int64_t m = e / 5;
    const Real near = mahoqc::basis::slater_functions(
        SlaterShell<Real>{2, 1, math::integer_power(Real(2), Index{2 * m})}, {Real(0), Real(Real(3) * least), Real(0)})[1];
    const Real expected = Real(3) * math::integer_power(Real(2), Index{5 * m - e}) / math::sqrt(math::pi<Real>());
    MAHOQC_CHECK(math::abs(Real(near - expected)) <= limit<Real>() * expected);
}

// Exponents and distances below the smallest normal number. At R = 0 an integral depends on the ratio of the
// exponents only, and in general on zeta_a R and zeta_b R.
template <RealScalar Real> void subnormal_arguments() {
    const Real normal = scalar_traits<Real>::smallest_normal();
    const Real least = math::adjacent(Real(0), true);
    std::vector<Real> exponents;
    for (const int k : {1, 2, 3, 5}) {
        exponents.push_back(Real(Real(k) * least));
    }
    for (const int k : {1, 2, 4, 8, 16}) {
        const Real x = normal / Real(k);
        if (x > least) {
            exponents.push_back(x);
            exponents.push_back(math::adjacent(x, true));
            exponents.push_back(math::adjacent(x, false));
        }
    }
    const auto same = [](const Real& value, const Real& expected) {
        MAHOQC_CHECK(math::abs(Real(value - expected)) <= limit<Real>());
    };
    for (const int n : {1, 2, 6}) {
        for (const SlaterKind kind : {SlaterKind::ss, SlaterKind::xx, SlaterKind::zz}) {
            if (n == 1 && kind != SlaterKind::ss) {
                continue;
            }
            const int other = n == 6 ? 5 : n + 1;
            const Real ratio_two = local_slater_overlap(kind, n, Real(1), other, Real(2), Real(0));
            const Real ratio_half = local_slater_overlap(kind, n, Real(2), other, Real(1), Real(0));
            MAHOQC_CHECK(math::abs(Real(ratio_two - ratio_half)) > Real(1) / Real(1024));
            for (const Real& zeta : exponents) {
                same(local_slater_overlap(kind, n, zeta, n, zeta, Real(0)), Real(1));
                same(local_slater_overlap(kind, n, zeta, n, zeta, Real(1)), Real(1));
                const Real twice = Real(2) * zeta;
                same(local_slater_overlap(kind, n, zeta, other, twice, Real(0)), ratio_two);
                same(local_slater_overlap(kind, n, twice, other, zeta, Real(0)), ratio_half);
            }
            same(local_slater_overlap(kind, n, Real(Real(3) * least), other, Real(Real(5) * least), Real(0)),
                 local_slater_overlap(kind, n, Real(3), other, Real(5), Real(0)));
        }
    }
    // With subnormal numbers: exponents near 2^-129 at 2^127 bohr in binary32, and the reverse.
    const Real small = normal / Real(8);
    if (small > Real(0)) {
        const Real long_distance = Real(1) / (Real(4) * small);
        const Real quarter = Real(1) / Real(4);
        for (const SlaterKind kind : kinds) {
            same(local_slater_overlap(kind, 2, small, 3, Real(Real(3) * small), long_distance),
                 local_slater_overlap(kind, 2, quarter, 3, Real(Real(3) * quarter), Real(1)));
            same(local_slater_overlap(kind, 2, long_distance, 3, Real(long_distance / Real(2)), small),
                 local_slater_overlap(kind, 2, quarter, 3, Real(quarter / Real(2)), Real(1)));
        }
    }
}

// STO-EQ-108 at R = 0, and the values near it.
template <RealScalar Real> void coinciding_centers() {
    const Real tiny = scalar_traits<Real>::epsilon() * scalar_traits<Real>::epsilon();
    for (int a = 1; a <= 6; ++a) {
        for (int b = 1; b <= 6; ++b) {
            const Real zeta_a = Real(a + 2) / Real(4), zeta_b = Real(2 * b + 3) / Real(8);
            // N N (a + b)! / (zeta_a + zeta_b)^(a + b + 1), squared, with factors near one.
            const Real sum = zeta_a + zeta_b;
            const Real left = Real(2) * zeta_a / sum, right = Real(2) * zeta_b / sum;
            std::int64_t factorial = 1;
            for (int m = 2; m <= a + b; ++m) {
                factorial *= m;
            }
            const Real both = math::from_integer<Real>(factorial);
            const Real square = math::integer_power(left, Index{2 * a + 1}) *
                                math::integer_power(right, Index{2 * b + 1}) *
                                (both / math::from_integer<Real>(mahoqc::basis::slater_factorial(a))) *
                                (both / math::from_integer<Real>(mahoqc::basis::slater_factorial(b)));
            const Real expected = math::sqrt(square);
            for (const Real& distance : {Real(0), tiny}) {
                for (const SlaterKind kind : kinds) {
                    const bool z_a = kind != SlaterKind::ss && kind != SlaterKind::sz;
                    const bool z_b = kind != SlaterKind::ss && kind != SlaterKind::zs;
                    if ((z_a && a < 2) || (z_b && b < 2)) {
                        continue;
                    }
                    const Real value = local_slater_overlap(kind, a, zeta_a, b, zeta_b, distance);
                    MAHOQC_CHECK(math::abs(Real(value - (z_a == z_b ? expected : Real(0)))) <= limit<Real>());
                }
            }
        }
    }
    // One function with itself, in the molecular frame: the unit matrix.
    const std::array<Real, 3> center{Real(1), Real(-2), Real(3)};
    const SlaterShell<Real> p{3, 1, Real(Real(7) / Real(4))}, s{3, 0, Real(Real(7) / Real(4))};
    const auto pp = slater_overlap(p, center, p, center);
    const auto sp = slater_overlap(s, center, p, center);
    for (Index j = 0; j < 3; ++j) {
        MAHOQC_CHECK(sp(0, j) == Real(0));
        for (Index i = 0; i < 3; ++i) {
            MAHOQC_CHECK(math::abs(Real(pp(i, j) - Real(i == j ? 1 : 0))) <= limit<Real>());
        }
    }
}

template <RealScalar Real> using Turn = std::array<std::array<Real, 3>, 3>;

template <RealScalar Real> std::array<Real, 3> turned(const Turn<Real>& o, const std::array<Real, 3>& x) {
    std::array<Real, 3> y{Real(0), Real(0), Real(0)};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            y[i] = y[i] + o[i][j] * x[j];
        }
    }
    return y;
}

// The blocks turn with the molecule; the transposed block belongs to the exchanged atoms; along z the
// block holds the integrals of the local frame.
template <RealScalar Real> void molecular_frame() {
    // (2, 3, 6; 3, -6, 2; 6, 2, -3) / 7 times a cyclic exchange of the axes: not its own inverse.
    const Turn<Real> turn{{{Real(Real(6) / Real(7)), Real(Real(2) / Real(7)), Real(Real(3) / Real(7))},
                           {Real(Real(2) / Real(7)), Real(Real(3) / Real(7)), Real(Real(-6) / Real(7))},
                           {Real(Real(-3) / Real(7)), Real(Real(6) / Real(7)), Real(Real(2) / Real(7))}}};
    const std::array<Real, 3> at_a{Real(Real(1) / Real(4)), Real(-1), Real(Real(1) / Real(2))};
    const std::array<Real, 3> at_b{Real(2), Real(Real(3) / Real(4)), Real(-1)};
    const auto turned_a = turned(turn, at_a), turned_b = turned(turn, at_b);
    const std::array<SlaterShell<Real>, 4> shells{
        {{2, 0, Real(Real(13) / Real(8))}, {2, 1, Real(Real(3) / Real(2))}, {4, 0, Real(2)}, {5, 1, Real(Real(9) / Real(4))}}};
    for (const auto& a : shells) {
        for (const auto& b : shells) {
            const auto block = slater_overlap(a, at_a, b, at_b);
            const auto after = slater_overlap(a, turned_a, b, turned_b);
            const auto exchanged = slater_overlap(b, at_b, a, at_a);
            const auto factor = [&turn](int l, Index i, Index j) -> Real {
                return l == 0 ? Real(1) : turn.at(static_cast<std::size_t>(i)).at(static_cast<std::size_t>(j));
            };
            for (Index j = 0; j < block.columns(); ++j) {
                for (Index i = 0; i < block.rows(); ++i) {
                    Real expected = Real(0);
                    for (Index m = 0; m < block.columns(); ++m) {
                        for (Index k = 0; k < block.rows(); ++k) {
                            expected = expected + factor(a.angular_momentum, i, k) * block(k, m) *
                                                      factor(b.angular_momentum, j, m);
                        }
                    }
                    MAHOQC_CHECK(math::abs(Real(after(i, j) - expected)) <= limit<Real>());
                    MAHOQC_CHECK(math::abs(Real(exchanged(j, i) - block(i, j))) <= limit<Real>());
                }
            }
            // B below A on the z axis: z points down in the local frame.
            const Real distance = Real(Real(5) / Real(2));
            const mahoqc::linalg::Matrix<Real> down = slater_overlap(a, {Real(1), Real(2), Real(3)}, b,
                                                                     {Real(1), Real(2), Real(Real(1) / Real(2))});
            const auto local = [&](SlaterKind kind) -> Real {
                return local_slater_overlap(kind, a.principal_quantum_number, a.exponent,
                                            b.principal_quantum_number, b.exponent, distance);
            };
            const Index z_a = a.angular_momentum == 0 ? 0 : 2, z_b = b.angular_momentum == 0 ? 0 : 2;
            const SlaterKind kind = z_a == 0 ? (z_b == 0 ? SlaterKind::ss : SlaterKind::sz)
                                             : (z_b == 0 ? SlaterKind::zs : SlaterKind::zz);
            const Real sign = (z_a == 0) == (z_b == 0) ? Real(1) : Real(-1);
            MAHOQC_CHECK(math::abs(Real(down(z_a, z_b) - sign * local(kind))) <= limit<Real>());
            if (z_a == 2 && z_b == 2) {
                MAHOQC_CHECK(math::abs(Real(down(0, 0) - local(SlaterKind::xx))) <= limit<Real>());
                MAHOQC_CHECK(math::abs(Real(down(1, 1) - local(SlaterKind::xx))) <= limit<Real>());
                MAHOQC_CHECK(down(0, 1) == Real(0) && down(0, 2) == Real(0));
            }
        }
    }
}

template <RealScalar Real> void refusals() {
    const Real one = Real(1);
    const Real infinite = scalar_traits<Real>::largest() * Real(2);
    const Real not_a_number = infinite - infinite;
    const auto local = [](SlaterKind kind, int a, const Real& x, int b, const Real& y, const Real& r) -> Real {
        return local_slater_overlap(kind, a, x, b, y, r);
    };
    MAHOQC_CHECK_THROWS(local(SlaterKind::ss, 0, one, 1, one, one), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(local(SlaterKind::ss, 1, one, -1, one, one), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(local(SlaterKind::zs, 1, one, 1, one, one), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(local(SlaterKind::sz, 1, one, 1, one, one), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(local(SlaterKind::xx, 2, one, 1, one, one), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(local(SlaterKind::ss, 7, one, 1, one, one), ErrorKind::unsupported);
    for (const Real& bad : {Real(0), Real(-1), infinite, not_a_number}) {
        MAHOQC_CHECK_THROWS(local(SlaterKind::ss, 1, bad, 1, one, one), ErrorKind::invalid_input);
        MAHOQC_CHECK_THROWS(local(SlaterKind::ss, 1, one, 1, bad, one), ErrorKind::invalid_input);
    }
    for (const Real& bad : {Real(-1), infinite, not_a_number}) {
        MAHOQC_CHECK_THROWS(local(SlaterKind::ss, 1, one, 1, one, bad), ErrorKind::invalid_input);
    }
    const SlaterShell<Real> s{1, 0, one}, d{3, 2, one};
    const std::array<Real, 3> origin{Real(0), Real(0), Real(0)}, other{one, one, one};
    MAHOQC_CHECK_THROWS(slater_overlap(s, origin, d, other), ErrorKind::unsupported);
    MAHOQC_CHECK_THROWS(slater_overlap(s, origin, s, {one, not_a_number, one}), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(mahoqc::basis::slater_functions(s, {one, not_a_number, one}), ErrorKind::invalid_input);
    const Real large = scalar_traits<Real>::largest();
    MAHOQC_CHECK_THROWS(slater_overlap(s, {large, one, one}, s, {Real(-large), one, one}),
                        ErrorKind::numerical_failure);
    // x = 2^16 - 1 is summed, twice that is refused, unless the bound gives zero.
    const Real flat = Real(1) / Real(16);
    const Real value = local(SlaterKind::ss, 1, Real(Real(65535) + flat), 1, flat, one);
    MAHOQC_CHECK(value > Real(0) && value < one);
    MAHOQC_CHECK_THROWS(local(SlaterKind::ss, 1, Real(131072), 1, flat, one), ErrorKind::numerical_failure);
    MAHOQC_CHECK(local(SlaterKind::ss, 1, Real(131072), 1, flat, Real(65536)) == Real(0));
    // Extreme but valid: no infinity, and zero at a distance without end.
    MAHOQC_CHECK(local(SlaterKind::zz, 6, one, 6, one, large) == Real(0));
    const Real least = scalar_traits<Real>::smallest_normal() * Real(1024);
    for (const SlaterKind kind : {SlaterKind::ss, SlaterKind::xx, SlaterKind::zz}) {
        MAHOQC_CHECK(math::abs(Real(local(kind, 6, least, 6, least, one) - one)) <= limit<Real>());
        MAHOQC_CHECK(math::abs(Real(local(kind, 6, Real(large / Real(4)), 6, Real(large / Real(4)), Real(0)) - one)) <=
                     limit<Real>());
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "usage: " << argv[0] << " <reference file> <type> <grid-0|grid-1|checks>"
                  << " [--mpfr-precision <bits>]\n";
        return 2;
    }
    const std::string path = argv[1];
    const std::string_view type = argv[2], group = argv[3];
    if (group != "grid-0" && group != "grid-1" && group != "checks") { return 2; }
    argv[3] = argv[0];
    return mahoqc::test::run(argc - 3, argv + 3, [&] {
        const Data data = read(path);
        mahoqc::test::for_each_real_type([&]<typename Real>(std::type_identity<Real>) {
            constexpr bool narrow = std::is_same_v<Real, mahoqc::Binary32> || std::is_same_v<Real, mahoqc::Binary64>;
            if (type != (narrow ? std::string_view("narrow") : scalar_traits<Real>::name)) { return; }
            if (group == "checks") {
                functions<Real>(data);
                functions_far_out<Real>();
                subnormal_arguments<Real>();
                coinciding_centers<Real>();
                molecular_frame<Real>();
                refusals<Real>();
            } else {
                references<Real>(data, group == "grid-0" ? 0U : 1U);
            }
        });
    });
}

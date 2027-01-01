#include "../src/refinement_control.hpp"
#include "mahoqc/gausslet/refinement.hpp"
#include "native.hpp"
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

// The checker rounds to the destination first. No decimal or host scalar.
template <RealScalar Real> Real read_value() {
    std::string text;
    check(bool(std::cin >> text), "Missing dyadic");
    const std::size_t start = text.front() == '-' ? 1U : 0U, end = text.find('p');
    check(end > start && end - start <= static_cast<std::size_t>(scalar_traits<Real>::precision()),
          "Dyadic precision");
    Real value(0);
    for (std::size_t i = start; i < end; ++i) {
        check(text[i] == '0' || text[i] == '1', "Invalid bit");
        value = 2 * value + (text[i] - '0');
    }
    value *= math::integer_power(Real(2), Index(std::stol(text.substr(end + 1))));
    return start ? Real(-value) : value;
}

template <RealScalar Real> void emit(Real value) {
    check(math::is_finite(value), "Nonfinite bank evidence");
    std::cout << (value < 0 ? " -" : " ");
    value = math::abs(value);
    Index exponent = 0;
    while (value >= 1) {
        value /= 2;
        ++exponent;
    }
    do {
        value *= 2;
        --exponent;
        const bool bit = value >= 1;
        std::cout << (bit ? '1' : '0');
        if (bit)
            value -= 1;
    } while (value != 0);
    std::cout << 'p' << exponent;
}

template <class Values> void line(std::string_view label, const Values& data) {
    std::cout << label;
    for (const auto& value : data)
        emit(value);
    std::cout << '\n';
}

template <RealScalar Real> void policy() {
    using Point = std::vector<Real>;
    const Point origin{Real(0)};
    int calls = 0;
    const auto step = [&](const Point&) {
        ++calls;
        return Point{Real(1)};
    };
    const Real edge = Real(1) / 65536;
    const auto inside = [&](const Point& x) { return x[0] <= edge; };
    const auto decreasing = [](const Point& x) -> Real { return Real(64 - x[0]); };
    const auto last = mahoqc::gausslet::detail::descend(origin, Real(1), step, inside,
                                                        [&](const Point& x) -> Real {
                                                            check(inside(x), "Outside pinned box");
                                                            return Real(2 - 65536 * x[0]);
                                                        });
    check(last[0] == edge && calls == 1, "Last halving");
    calls = 0;
    try {
        mahoqc::gausslet::detail::descend(
            origin, Real(0), step, [](const Point&) { return true; }, decreasing);
        throw std::runtime_error("Missing update cap");
    } catch (const Error& e) {
        check(e.kind() == ErrorKind::not_converged && calls == 32, "Update cap");
    }
    int trials = 0;
    try {
        mahoqc::gausslet::detail::descend(
            origin, Real(0), step,
            [&](const Point& x) {
                check(x[0] == math::integer_power(Real(2), -Index(trials)), "Halving schedule");
                ++trials;
                return true;
            },
            [](const Point&) { return Real(1); });
        throw std::runtime_error("Accepted equal bound");
    } catch (const Error& e) {
        check(e.kind() == ErrorKind::not_converged && trials == 17, "Halving cap");
    }
}

// Include automatic rows, the first free row of each parity and both
// Fourier origins. TWV-EQ-004 uses the actual signed lattice offsets.
template <RealScalar Real> void diagnostics(const Bank<Real>& bank, int low, int high) {
    const auto& c = bank.columns[0];
    const Real root = math::sqrt(Real(3));
    line("sqrt3", std::array{root});
    for (std::size_t h = 0; h < 3; ++h) {
        const auto& column = bank.columns[h];
        for (int alt = 0; alt <= 1; ++alt) {
            const int last = alt ? high + 1 : h ? low + 1 : 2 * low;
            for (int m = 0; m <= last; ++m) {
                std::cout << "row " << h << ' ' << alt << ' ' << m;
                emit(moment_sum(column, m, alt != 0, h != 0));
                emit(moment_sum(column, m, alt != 0, false));
                std::cout << '\n';
            }
        }
    }
    for (Index origin = 0; origin <= 1; ++origin)
        for (Index n = 0; n < 3; ++n)
            for (Index m = 0; m <= low; ++m) {
                Real sum(0);
                Index k = c.first;
                for (const Real& tap : c.values) {
                    if ((n - k) % 3 == 0)
                        sum +=
                            tap * math::integer_power(math::from_integer<Real>(n - k - origin), m);
                    ++k;
                }
                std::cout << "polynomial " << origin << ' ' << n << ' ' << m;
                emit(Real(root * sum));
                std::cout << '\n';
            }
    // TWV-EQ-105: multiply the Taylor coefficient by (2L)!.
    Real energy(0), binomial(1);
    for (std::size_t h = 1; h < 3; ++h) {
        const Real leading = moment_sum(bank.columns[h], low, false, true);
        energy += leading * leading;
    }
    for (int j = 1; j <= low; ++j)
        binomial = binomial * Real(low + j) / Real(j);
    const Real predicted = (low % 2 ? 1 : -1) * binomial * energy / (2 * root);
    line("even", std::array{predicted});
}

template <RealScalar Real> void consume(std::size_t n, int low, int high) {
    policy<Real>();
    // Branch metadata is a split unwrapped lift, not an argument for
    // resynthesis. Only the small native controls need a scalar target.
    std::vector<Real> whole, remainder;
    for (std::size_t k = 0; k < n; ++k)
        whole.push_back(read_value<Real>());
    for (std::size_t k = 0; k < n; ++k)
        remainder.push_back(read_value<Real>());
    line("whole", whole);
    line("remainder", remainder);
    Bank<Real> bank;
    for (std::size_t k = 0; k <= n; ++k)
        for (std::size_t h = 0; h < 3; ++h) {
            const auto range = mahoqc::gausslet::detail::envelope(Index(n), h);
            auto col = mahoqc::gausslet::detail::zeros<Real>(range);
            for (Real& v : col.values)
                v = read_value<Real>();
            line(k ? "tangent" : "column", col.values);
            if (!k)
                bank.columns[h] = std::move(col);
        }
    diagnostics(bank, low, high);
    if (n != 2)
        return;
    for (std::size_t k = 0; k < n; ++k)
        bank.angles.push_back(whole[k] + remainder[k]);
    std::vector<Real> x{read_value<Real>(), read_value<Real>()};
    x[0] += Real(1) / 256;
    const Real tolerance = scalar_traits<Real>::epsilon() * 32; // 64u; leave room for synthesis
    for (int k = 0; k <= 32; ++k) {
        line("native", x);
        line("elementary", std::array<Real, 5>{math::sqrt(Real(2)), math::cos(x[0]),
                                               math::sin(x[0]), math::cos(x[1]), math::sin(x[1])});
        const auto correction = native_correction<Real>(x, high != 0);
        line("sigma", correction.singular);
        line("step", correction.step);
        if (math::abs(Real(x[0] - bank.angles[0])) <= tolerance &&
            math::abs(Real(x[1] - bank.angles[1])) <= tolerance) {
            const auto solved = synthesize<Real>(x);
            for (const auto& col : solved.columns)
                line("column", col.values);
            for (std::size_t j = 0; j < n; ++j)
                for (const auto& col : mahoqc::gausslet::detail::propagate<Real>(x, j).columns)
                    line("tangent", col.values);
            diagnostics(solved, low, high);
            return;
        }
        for (std::size_t j = 0; j < n; ++j)
            x[j] += correction.step[j];
    }
    throw std::runtime_error("Native Newton cap");
}

#if defined(MAHOQC_ENABLE_MPFR)
template <RealScalar Real> void guard(std::size_t n, int family, int exponent, int target) {
    std::vector<Real> center;
    for (std::size_t k = 0; k < n; ++k)
        center.push_back(read_value<Real>());
    const auto result = refine(static_cast<FilterClass>(family), center, exponent, target,
                               [](const Evidence<Real>& e) { line(e.event, e.values); });
    line("bounds", std::array{result.distance, result.tap_radius, result.tangent_radius});
    line("angles", result.bank.angles);
    line("returned-residual", result.residual);
    line("returned-radius", result.residual_radius);
    line("returned-sigma", result.singular);
    const auto sequence = [](std::string_view label, const Sequence<Real>& col) {
        std::cout << label << ' ' << col.first;
        for (const Real& v : col.values)
            emit(v);
        std::cout << '\n';
    };
    for (const auto& col : result.bank.columns)
        sequence("column", col);
    for (const auto& tangent : result.tangents)
        for (const auto& col : tangent)
            sequence("tangent", col);
}
#endif
} // namespace

int main(int argc, char** argv) try {
    if (argc != 7)
        return 2;
    const int bits = std::stoi(argv[1]), a = std::stoi(argv[3]), b = std::stoi(argv[4]);
    const std::size_t n = std::stoul(argv[2]);
    check(n >= 2 && n <= 8, "Bank depth");
    establish_numerical_context({bits >= 256 ? bits : 256});
#if defined(MAHOQC_ENABLE_MPFR)
    if (std::string_view(argv[5]) == "guard")
        guard<MultiPrecision>(n, a, b, std::stoi(argv[6]));
    else if (bits == 256)
        consume<MultiPrecision>(n, a, b);
    else
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        if (bits == 113)
        consume<Binary128>(n, a, b);
    else
#endif
        if (bits == 24)
        consume<Binary32>(n, a, b);
    else if (bits == 53)
        consume<Binary64>(n, a, b);
    else
        return 2;
    return std::cout ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

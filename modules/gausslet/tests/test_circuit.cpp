#include "mahoqc/gausslet/circuit.hpp"

#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template <typename Call> void rejects(ErrorKind kind, Call call) {
    try {
        call();
    } catch (const Error& error) {
        require(error.kind() == kind, "Wrong gausslet error kind");
        return;
    }
    throw std::runtime_error("Invalid gausslet request accepted");
}

// Exact dyadics for the separate verifier. Only scale by powers of two.
template <RealScalar Real> void emit(Real value) {
    require(math::is_finite(value), "Nonfinite test output");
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
        if (bit) {
            value -= 1;
        }
    } while (value != 0);
    std::cout << 'p' << exponent;
}

template <RealScalar Real> void dump(Index depth, std::string_view mode) {
    std::vector<Real> angles;
    for (Index k = 1; k <= depth; ++k) {
        const Real signed_layer = math::from_integer<Real>(k % 2 ? -k : k);
        Real angle = signed_layer / 7;
        if (mode == "zero") {
            angle = 0;
        } else if (mode == "right") {
            angle = math::pi<Real>() / 2;
        }
        angles.push_back(angle);
    }
    const auto bank = synthesize<Real>(angles);
    std::cout << scalar_traits<Real>::precision() << ' ' << depth << ' ' << mode;
    emit(math::sqrt(Real(2)));
    for (const Real& angle : bank.angles) {
        emit(angle);
        emit(math::cos(angle));
        emit(math::sin(angle));
    }
    std::cout << '\n';
    for (std::size_t h = 0; h < 3; ++h) {
        const auto& column = bank.columns[h];
        std::array<Sequence<Real>, 3> impulse;
        for (Index j : {-2, 1}) {
            impulse[h] = {j, {Real(1)}};
            const auto shifted = synthesize(bank, impulse);
            require(shifted.first == column.first + 3 * j && shifted.values == column.values,
                    "Translated signed impulse");
        }
        std::cout << column.first;
        for (const Real& tap : column.values) {
            emit(tap);
        }
        std::cout << '\n';
    }
}

template <typename Complex> Complex inner(const Sequence<Complex>& x, const Sequence<Complex>& y) {
    using Real = typename scalar_traits<Complex>::real_type;
    require(x.first == y.first && x.values.size() == y.values.size(), "Inner product range");
    Complex sum(0);
    for (std::size_t i = 0; i < x.values.size(); ++i) {
        const Complex bra(Real(x.values[i].real()), Real(-x.values[i].imag()));
        sum += bra * y.values[i];
    }
    return sum;
}

template <RealScalar Real> void finite() {
    using Complex = typename scalar_traits<Real>::complex_type;
    const std::array<Real, 2> angles{Real(-1) / 7, Real(2) / 7};
    const auto bank = synthesize<Real>(angles);
    const std::array<Range, 3> ranges{{{-3, 4}, {0, 2}, {2, 3}}};
    std::array<Sequence<Complex>, 3> input;
    for (std::size_t h = 0; h < 3; ++h) {
        input[h].first = ranges[h].first;
        for (Index i = 0; i < ranges[h].count; ++i) {
            input[h].values.emplace_back(math::from_integer<Real>(i + 1) / 16,
                                         math::from_integer<Real>(static_cast<Index>(h) - i - 1) /
                                             16);
        }
    }
    // Bank destination ceiling 128u; the test vectors have norm below one.
    const Real limit = 64 * scalar_traits<Real>::epsilon();
    const auto close = [limit](const Complex& delta) -> bool {
        return math::abs(Real(delta.real())) <= limit && math::abs(Real(delta.imag())) <= limit;
    };
    const auto full = synthesize(bank, input);
    require(full.first == -13 && full.values.size() == 33, "Full translated support");
    auto padded = synthesize(bank, input, 2);
    require(padded.first == -15 && padded.values.size() == 37, "Halo endpoints");
    for (std::size_t i = 0; i < padded.values.size(); ++i) {
        const Complex expected = i < 2 || i >= 35 ? Complex(0) : full.values[i - 2];
        require(close(Complex(padded.values[i] - expected)), "Halo wrap or crop");
    }
    const auto back = analyze(bank, ranges, padded, 2);
    Complex norm(0);
    for (std::size_t h = 0; h < 3; ++h) {
        norm += inner(input[h], input[h]);
        require(back[h].first == input[h].first && back[h].values.size() == input[h].values.size(),
                "Recovered channel interval");
        for (std::size_t i = 0; i < input[h].values.size(); ++i) {
            require(close(Complex(back[h].values[i] - input[h].values[i])),
                    "Analysis after synthesis");
        }
    }
    // Sum of squared integer component numerators: 60 + 6 + 16.
    require(close(Complex(norm - Complex(Real(82) / 256, Real(0)))), "Conjugated complex norm");
    auto probe = padded;
    for (std::size_t i = 0; i < probe.values.size(); ++i) {
        probe.values[i] = Complex(Real(i % 3 == 0 ? 1 : -1) / 16, Real(1) / 16);
    }
    const auto adjoint = analyze(bank, ranges, probe, 2);
    Complex rhs(0);
    for (std::size_t h = 0; h < 3; ++h) {
        rhs += inner(input[h], adjoint[h]);
    }
    require(close(Complex(inner(padded, probe) - rhs)), "Complex adjoint identity");
    for (Complex& x : probe.values) {
        x = Complex(0);
    }
    probe.values.front() = Complex(Real(0), Real(1));
    const auto projection = synthesize(bank, analyze(bank, ranges, probe, 2), 2);
    for (const Complex& x : projection.values) {
        require(close(x), "Halo impulse projector");
    }
    std::array<Sequence<Real>, 3> single;
    const auto empty = synthesize(bank, single, 2);
    require(empty.first == 0 && empty.values.empty(), "Empty synthesis");
    const auto none = analyze(bank, {}, empty, 2);
    for (const auto& column : none) {
        require(column.values.empty(), "Empty analysis");
    }
    for (std::size_t h = 0; h < 3; ++h) {
        single[h] = {-2, {Real(1)}};
        const auto shifted = synthesize(bank, single);
        require(shifted.first == -10 && shifted.values == bank.columns[h].values,
                "Single-channel translation");
        // TWV-EQ-002: j = -2 is the second slot of [-3, -2]. Adding an
        // earlier zero extends the hull by three sites without moving any tap.
        single[h] = {-3, {Real(0), Real(1)}};
        const auto ordered = synthesize(bank, single);
        auto expected = shifted.values;
        expected.insert(expected.begin(), 3, Real(0));
        require(ordered.first == -13 && ordered.values == expected, "Ordered real impulse");
        std::array<Range, 3> slots{};
        slots[h] = {-3, 2};
        const std::size_t unused = (h + 1) % 3;
        slots[unused] = {7, 0};
        const auto recovered = analyze(bank, slots, ordered);
        const auto& values = recovered[h].values;
        require(values.size() == 2 && math::abs(values[0]) <= limit &&
                    math::abs(Real(values[1] - 1)) <= limit,
                "Ordered real analysis");
        require(recovered[unused].first == 7 && recovered[unused].values.empty(),
                "Empty channel origin");
        single[h] = {};
    }
    const ErrorKind invalid = ErrorKind::invalid_input;
    rejects(invalid, [&] { synthesize<Real>({}); });
    const Real infinity = scalar_traits<Real>::largest() * 2;
    rejects(invalid, [&] { synthesize<Real>(std::array<Real, 1>{infinity}); });
    const Real nan = infinity - infinity;
    rejects(invalid, [&] { synthesize<Real>(std::array<Real, 1>{nan}); });
    input[0].values[0] = Complex(Real(0), nan);
    rejects(invalid, [&] { synthesize(bank, input); });
    input[0].values[0] = Complex(Real(1), Real(0));
    rejects(invalid, [&] { synthesize(bank, input, -1); });
    rejects(invalid, [&] { analyze(bank, ranges, padded); });
    ++padded.first;
    rejects(invalid, [&] { analyze(bank, ranges, padded, 2); });
    auto bad = ranges;
    bad[1].count = -1;
    rejects(invalid, [&] { analyze(bank, bad, padded, 2); });
    single[0] = {0, {infinity}};
    rejects(invalid, [&] { synthesize(bank, single); });
    constexpr Index maximum = std::numeric_limits<Index>::max();
    single[0] = {maximum, {Real(1)}};
    rejects(ErrorKind::unsupported, [&] { synthesize(bank, single); });
    single[0].first = -maximum / 4;
    single[1] = {maximum / 4, {Real(1)}};
    rejects(ErrorKind::unsupported, [&] { synthesize(bank, single); });
    rejects(ErrorKind::unsupported, [&] { synthesize(bank, input, maximum); });
}

template <RealScalar Real> void run(std::string_view mode) {
    if (mode.empty()) {
        finite<Real>();
    } else if (mode == "--long") {
        for (Index depth : {1, 2, 4, 10}) {
            for (const char* rotation : {"zero", "right", "general"}) {
                dump<Real>(depth, rotation);
            }
        }
    } else {
        dump<Real>(2, "general");
    }
}
} // namespace

int main(int argc, char** argv) try {
    establish_numerical_context();
    const std::string_view mode = argc > 1 ? argv[1] : "";
    run<Binary32>(mode);
    run<Binary64>(mode);
#if defined(MAHOQC_ENABLE_BINARY128)
    run<Binary128>(mode);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    run<MultiPrecision>(mode);
#endif
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet/coulomb_sum.hpp"
#include "mahoqc/gausslet/one_body.hpp"

#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Probe of the mapped basis and its one-body integrals. It reads a complete
// line, then commands with exact dyadics, and writes exact dyadics.
// tools/symbolic/integrate_gausslet.py owns every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;

std::string word() {
    std::string text;
    if (!(std::cin >> text))
        throw std::runtime_error("Missing probe input");
    return text;
}

Index count() { return std::stol(word()); }

// A number of the input that is used before the library can check it.
Index count(Index least, Index most) {
    const Index x = count();
    if (x < least || x > most)
        throw std::runtime_error("Probe number out of range");
    return x;
}

int small_count() {
    return static_cast<int>(
        count(std::numeric_limits<int>::min(), std::numeric_limits<int>::max()));
}

std::vector<Dyadic> dyadics(Index n) {
    std::vector<Dyadic> result;
    for (; n > 0; --n)
        result.push_back(parse_dyadic(word()));
    return result;
}

template <RealScalar Real> Real number() {
    const std::string text = word();
    const Real infinity = -math::log(Real(0));
    if (text == "inf")
        return infinity;
    if (text == "nan")
        return infinity - infinity;
    const Stored<Real> x = store<Real>(parse_dyadic(text));
    if (x.error != 0)
        throw std::runtime_error("Probe input is not exact");
    return x.value;
}

template <RealScalar Real> std::vector<Real> numbers() {
    std::vector<Real> result(static_cast<std::size_t>(count(0, 1 << 20)));
    for (Real& x : result)
        x = number<Real>();
    return result;
}

WidthRatio width() {
    const int numerator = small_count();
    return {numerator, small_count()};
}

// The complete set of the design, "Without MPFR".
template <RealScalar Real> Line<Real> read_line() {
    const Stored<Real> spacing = store<Real>(parse_dyadic(word()));
    const WidthRatio ratio = width();
    const int stages = small_count();
    Domain domain;
    domain.sites = count();
    domain.extent = count();
    Budgets<Real> budgets;
    for (Real* x : {&budgets.point[0], &budgets.point[1], &budgets.point[2], &budgets.area,
                    &budgets.moment, &budgets.metric})
        *x = number<Real>();
    const std::vector<Dyadic> prepared = dyadics(count());
    std::vector<Real> weighted;
    for (const Dyadic& x : prepared) {
        const Stored<Real> y = store<Real>(x);
        weighted.push_back(mahoqc::gausslet::detail::outward(Real(y.value + y.error), 1));
    }
    FineTable table;
    table.width = width();
    table.precision = count();
    table.cutoff = count();
    table.lower = dyadics(count());
    table.upper = dyadics(count());
    table.omitted = parse_dyadic(word());
    table.tail = parse_dyadic(word());
    // The 1 - 2 first amplitudes must be countable.
    const Index first = count(-(std::numeric_limits<Index>::max() / 2), 0);
    Amplitudes<Real> taps =
        receive<Real>(first, dyadics(1 - 2 * first), stages, ratio, prepared.at(0));
    return assemble(spacing, std::move(taps), std::move(weighted), table, budgets, domain);
}

template <RealScalar Real> void put(const Real& x) { std::cout << ' ' << text(exact_dyadic(x)); }

template <RealScalar Work> void put(const Quadrature<Work>& q) {
    std::cout << ' ' << q.nodes << ' ' << q.halo << ' ' << q.window << ' ' << q.halved;
    for (const Work& x : {q.step, q.largest, q.scale, q.alternation, q.refinement, q.omitted,
                          q.enlargement, q.amplitude, q.position, q.rounding, q.total()})
        put(x);
}

template <RealScalar Real, RealScalar Work> class Probe {
  public:
    explicit Probe(Line<Work> line) : original_(std::move(line)), line_(original_) {}

    void run() {
        for (std::string name; std::cin >> name;) {
            // All arguments are read before the call that may refuse them.
            try {
                command(name);
            } catch (const Error& e) {
                std::cout << "error " << to_string(e.kind()) << ' ' << e.what();
            }
            std::cout << '\n';
        }
    }

  private:
    const MappedBasis<Real, Work>& basis() const {
        if (!basis_)
            throw Error(ErrorKind::invalid_input, "Probe without a basis");
        return *basis_;
    }

    void put_all(const std::string& name, const OneBody<Real, Work>& x, Index centers) {
        std::cout << name << ' ' << x.size << ' ' << x.exponents << ' ' << centers;
        for (Index c = 0; c < centers; ++c)
            for (Index k = 0; k < x.exponents; ++k) {
                put(x.records.at(static_cast<std::size_t>(k + x.exponents * c)));
                for (Index j = 0; j < x.size; ++j)
                    for (Index i = 0; i < x.size; ++i)
                        put(x(i, j, k, c));
            }
    }

    // A certificate may only be shortened.
    static Index shorter(const Work& x, Index certified) {
        if (!(x >= 0 && x <= math::from_integer<Work>(certified)))
            throw std::runtime_error("Probe domain beyond the certificate");
        return mahoqc::gausslet::detail::to_index(x);
    }

    // Declared changes of the line, after its checks.
    void change(const std::string& kind, const Work& x) {
        const std::size_t middle = static_cast<std::size_t>(-line_.expansion.taps.first);
        if (kind == "tap")
            line_.expansion.taps.values.at(middle) += x;
        else if (kind == "storage")
            line_.expansion.storage.at(middle) = x;
        else if (kind == "factor")
            for (Work& tap : line_.expansion.taps.values)
                tap *= x;
        else if (kind == "spacing")
            line_.spacing.value = x;
        else if (kind == "spacing-error")
            line_.spacing.error = x;
        else if (kind == "sites")
            line_.domain.sites = shorter(x, original_.domain.sites);
        else if (kind == "extent")
            line_.domain.extent = shorter(x, original_.domain.extent);
        else
            throw std::runtime_error("Unknown change " + kind);
    }

    void command(const std::string& name) {
        if (name == "change") {
            const std::string kind = word();
            change(kind, number<Work>());
            std::cout << name;
        } else if (name == "reset") { // the line as it was read, and no basis
            line_ = original_;
            basis_.reset();
            std::cout << name;
        } else if (name == "basis") {
            MapSpec<Real> spec{numbers<Real>(), numbers<Real>(), {}, Real(1), Real(0)};
            if (const std::vector<Real> strength = numbers<Real>(); !strength.empty())
                spec.strength = strength[0];
            spec.spacing = number<Real>();
            spec.offset = number<Real>();
            const Index first = count(), last = count();
            Accuracy accuracy{count()};
            accuracy.more_sites = count();
            accuracy.more_nodes = count();
            basis_.reset();
            basis_.emplace(line_, CoordinateMap<Real, Work>(std::move(spec)), first, last,
                           accuracy);
            std::cout << name << ' ' << basis().size() << ' ' << basis().first() << ' '
                      << basis().steps() << ' ' << basis().halo();
            put(basis().sharp_step());
            put(basis().density_bound());
            for (const Stored<Real>& x : basis().sites()) {
                put(x.value);
                put(x.error);
            }
            for (const Real& w : basis().weights())
                put(w);
            put(basis().weight_ratio());
            put(basis().weight_record());
        } else if (name == "power") {
            const int power = small_count();
            put_all(name, position_power(basis(), power), 1);
        } else if (name == "kinetic") {
            put_all(name, kinetic(basis()), 1);
        } else if (name == "factors") {
            const std::vector<Real> exponents = numbers<Real>(), centers = numbers<Real>();
            put_all(name, gaussian_factors(basis(), exponents, centers),
                    mahoqc::gausslet::detail::size(centers.size()));
        } else if (name == "sum") {
            const Real tolerance = number<Real>(), range = number<Real>(), last = number<Real>();
            const auto s = coulomb_sum<Work>(SumRequest<Real>{tolerance, range, last});
            std::cout << name;
            for (const auto* values : {&s.exponents, &s.weights})
                for (const Real& x : *values)
                    put(x);
        } else if (name == "attempt") { // the decision alone, on four given parts
            const int level = static_cast<int>(count(0, 1));
            const bool sampled = count() != 0;
            const std::vector<Work> sums = numbers<Work>(), sizes = numbers<Work>(),
                                    demand = numbers<Work>();
            const auto parts = [&](int k) {
                const auto i = static_cast<std::size_t>(k);
                mahoqc::gausslet::detail::Partial<Work> x{linalg::Matrix<Work>(1, 1), sizes.at(0),
                                                          sizes.at(1), sizes.at(2), 1};
                x.sum(0, 0) = sums.at(i);
                return x;
            };
            const auto x = mahoqc::gausslet::detail::attempt(
                level,
                mahoqc::gausslet::detail::Demand<Work>{demand.at(0), demand.at(1), demand.at(2),
                                                       demand.at(3), sampled, demand.at(4),
                                                       demand.at(5)},
                parts, [&](const linalg::Matrix<Work>&) { return demand.at(6); });
            std::cout << name << ' ' << x.accepted;
            put(x.values(0, 0));
            put(x.record);
        } else {
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    Line<Work> original_, line_;
    std::optional<MappedBasis<Real, Work>> basis_;
};

template <RealScalar Real, RealScalar Work> void run() {
    Probe<Real, Work>(read_line<Work>()).run();
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    establish_numerical_context({bits >= 256 ? bits : 256});
#if defined(MAHOQC_ENABLE_MPFR)
    if (bits >= 256)
        run<MultiPrecision, MultiPrecision>();
    else
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        if (bits == 113)
        run<Binary128, Binary128>();
    else
#endif
        if (bits == 24)
        run<Binary32, Binary64>(); // prepared in binary64, rounded once
    else if (bits == 53)
        run<Binary64, Binary64>();
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

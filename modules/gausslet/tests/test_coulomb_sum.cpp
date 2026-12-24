#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet/coulomb_sum.hpp"
#include "mahoqc/gausslet/transfer.hpp"

#include <array>
#include <charconv>
#include <cstddef>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>

// Probe of the Gaussian sum for 1/r. It reads commands with exact dyadics and
// writes exact dyadics; tools/symbolic/integrate_gausslet.py owns every
// expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;

std::string word() {
    std::string text;
    if (!(std::cin >> text))
        throw std::runtime_error("Missing probe input");
    return text;
}

// Two integers far enough from the ends of the type that the helpers can negate
// them and form their neighbors. Real requests never come near this limit.
std::array<Index, 2> integers() {
    const std::array<std::string, 2> words{word(), word()};
    std::array<Index, 2> result{};
    constexpr Index limit = Index(1) << 61;
    for (std::size_t i = 0; i < words.size(); ++i) {
        const char* const end = words[i].data() + words[i].size();
        const auto [stop, status] = std::from_chars(words[i].data(), end, result[i]);
        if (status != std::errc() || stop != end || result[i] < -limit || result[i] > limit)
            throw Error(ErrorKind::invalid_input, "Probe integer");
    }
    return result;
}

template <RealScalar Real> Real exact(const std::string& text) {
    const Stored<Real> x = store<Real>(parse_dyadic(text));
    if (x.error != 0)
        throw std::runtime_error("Probe input is not exact");
    return x.value;
}

// A dyadic, alone or times the square root of the smallest normal number
// ("low*") or its inverse ("high*"): the ends of the mpfr range are too far
// away for the exchange.
template <RealScalar Real> Real number() {
    const std::string text = word();
    const Real infinity = -math::log(Real(0));
    if (text == "inf")
        return infinity;
    if (text == "-inf")
        return -infinity;
    if (text == "nan")
        return infinity - infinity;
    const std::size_t star = text.find('*');
    if (star == std::string::npos)
        return exact<Real>(text);
    const Real low = math::sqrt(scalar_traits<Real>::smallest_normal());
    const Real x = exact<Real>(text.substr(star + 1));
    return text.starts_with("low") ? Real(low * x) : Real(x / low);
}

template <RealScalar Real> void put(const Real& x) { std::cout << ' ' << text(exact_dyadic(x)); }

template <RealScalar Real, RealScalar Work> class Probe {
  public:
    void run() {
        for (std::string name; std::cin >> name;) {
            try {
                command(name);
            } catch (const Error& e) {
                std::cout << "error " << to_string(e.kind()) << ' ' << e.what();
            }
            std::cout << '\n';
        }
    }

  private:
    void command(const std::string& name) {
        if (name == "sum" || name == "accept") {
            SumRequest<Real> request;
            request.tolerance = number<Real>();
            request.range = number<Real>();
            request.last_node = number<Real>();
            sum_.reset();
            sum_ = coulomb_sum<Work>(request);
            const GaussianSum<Real>& s = *sum_;
            std::cout << name << ' ' << s.first << ' ' << s.last << ' ' << s.exponents.size() << ' '
                      << s.weights.size();
            if (name == "accept")
                return;
            for (const Real& x : {s.step, s.node, s.alias, s.merged, s.rounding, s.evaluation})
                put(x);
            for (const Real& x : s.exponents)
                put(x);
            for (const Real& x : s.weights)
                put(x);
        } else if (name == "value") {
            // Direct evaluation in Real, in the order of the terms. The square
            // of r could overflow where the argument is ordinary.
            const Real r = number<Real>();
            if (!sum_)
                throw Error(ErrorKind::invalid_input, "Probe without a sum");
            Real value(0);
            for (std::size_t k = 0; k < sum_->exponents.size(); ++k)
                value += sum_->weights[k] * math::exp(Real(-Real(sum_->exponents[k] * r) * r));
            std::cout << name;
            put(value);
        } else if (name == "terms") {
            const auto [first, last] = integers();
            const Index count = gausslet::detail::terms(first, last);
            std::cout << name << ' ' << count;
        } else if (name == "settle") {
            const auto [guess, last] = integers();
            const Index q =
                gausslet::detail::settle(guess, [end = last](Index k) { return k <= end; });
            std::cout << name << ' ' << q;
        } else {
            throw std::runtime_error("Unknown probe command");
        }
    }

    std::optional<GaussianSum<Real>> sum_;
};
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    establish_numerical_context({bits >= 256 ? bits : 256});
    if (bits == 24)
        Probe<Binary32, Binary64>().run();
    else if (bits == 53)
        Probe<Binary64, Binary64>().run();
#if defined(MAHOQC_ENABLE_BINARY128)
    else if (bits == 113)
        Probe<Binary128, Binary128>().run();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    else if (bits >= 256)
        Probe<MultiPrecision, MultiPrecision>().run();
#endif
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet/discovery.hpp"
#include <chrono>
#include <ctime>
#include <iostream>
#include <string>

using namespace mahoqc;
using namespace mahoqc::gausslet;

// Lossless transport; never decimal-round an angle or a bound.
template <RealScalar Real> void trace(const Evidence<Real>& e) {
    std::cout << e.ordinal << ' ' << e.update << ' ' << e.trial << ' ' << e.event;
    for (const Real& x : e.values) {
        mpfr_exp_t exponent = 0;
        char* digits = mpfr_get_str(nullptr, &exponent, 16, 0, x.get_mpfr_t(), MPFR_RNDN);
        if (!digits)
            throw std::bad_alloc();
        const std::string text(digits);
        mpfr_free_str(digits);
        const long places = static_cast<long>(text.size()) - (text.front() == '-' ? 1 : 0);
        std::cout << ' ' << text << 'p' << 4 * (exponent - places);
    }
    std::cout << '\n';
}

int main(int argc, char** argv) {
    if (argc != 3)
        return 2;
    const auto begin = std::chrono::steady_clock::now();
    const std::clock_t cpu = std::clock();
    int status = 0;
    try {
        establish_numerical_context({std::stol(argv[1])});
        replay(static_cast<FilterClass>(std::stoi(argv[2])), trace<MultiPrecision>);
    } catch (const Error& e) {
        std::cerr << e.what() << '\n';
        status = e.kind() == ErrorKind::not_converged ? 3 : 1;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        status = 1;
    }
    const std::chrono::nanoseconds elapsed = std::chrono::steady_clock::now() - begin;
    std::cout << "time " << elapsed.count() << ' ' << std::clock() - cpu << ' ' << CLOCKS_PER_SEC
              << '\n';
    return std::cout ? status : 1;
}

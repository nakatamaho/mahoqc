// The time of one residual in both forms, recorded in docs/verification/cc.md. It
// judges nothing; it is not a test. The data are random numbers of ordinary size.
#include "closed_model.hpp"

#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/cc/residual.hpp"

#include <chrono>
#include <iomanip>

int main(int argc, char** argv) {
    using namespace mahoqc;
    using namespace mahoqc::cc;
    using namespace mahoqc::cc::test;
    using R = std::type_identity_t<Binary64>;
    try {
        check(argc == 3, "usage: measure_cc_closed_shell N O");
        const Index n = std::stoll(argv[1]), o = std::stoll(argv[2]);
        const OrbitalCounts active{o, n - o};
        auto p = closed_problem<R>(n, active, 0, 1);
        for (Index k = 0; k < p.w.size(); ++k) {
            p.w.data()[k] /= R(7);
        }
        const AoBackend<R> backend(p.h.view(), p.eri());
        const auto blocks = p.space(backend);
        const auto closed = reduced(blocks);
        const auto t = reduced(p.t);
        const auto timed = [&](const ReferenceSpace<R>& space, const Amplitudes<R>& at) {
            const auto start = std::chrono::steady_clock::now();
            auto r = residual(space, backend, at);
            const std::chrono::duration<R> s = std::chrono::steady_clock::now() - start;
            return std::pair{std::move(r), s.count()};
        };
        std::cout << std::setprecision(4);
        for (int round = 0; round < 3; ++round) {
            const auto [a, one] = timed(closed, t);
            const auto [b, two] = timed(blocks, p.t);
            R most(0), off(0);
            compare(expanded(a.omega), b.omega, [&](const char*, R x, R y) {
                most = std::max(most, math::abs(y));
                off = std::max(off, math::abs(x - y));
            });
            std::cout << "n " << n << " o " << o << ": closed shell " << one << " s, spin blocks "
                      << two << " s, largest difference " << off << " of " << most << '\n';
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

// The processor time of the triples in both forms, recorded in docs/verification/cc.md. It
// judges nothing; it is not a test. The data are random numbers of ordinary size.
#include "../src/triples.hpp"
#include "closed_model.hpp"

#include "mahoqc/cc/ao_backend.hpp"

#include <ctime>
#include <iomanip>

int main(int argc, char** argv) {
    using namespace mahoqc;
    using namespace mahoqc::cc;
    using namespace mahoqc::cc::test;
    using R = std::type_identity_t<Binary64>;
    try {
        check(argc == 3, "usage: measure_cc_triples N O");
        const Index n = std::stoll(argv[1]), o = std::stoll(argv[2]), v = n - o;
        auto p = closed_problem<R>(n, {o, v}, 0, 1);
        for (Index k = 0; k < p.w.size(); ++k) {
            p.w.data()[k] /= R(7);
        }
        const AoBackend<R> backend(p.h.view(), p.eri());
        auto blocks = p.space(backend);
        for (auto& c : blocks.spins) {
            for (Index q = 0; q < n; ++q) {
                c.energies(q) = q < o ? R(q - o) : R(1 + q - o);
            }
        }
        blocks.gap_limit = R(0);
        const auto closed = reduced(blocks);
        const auto t = reduced(p.t);
        const auto seconds = [](auto&& action) -> R {
            const std::clock_t start = std::clock();
            action();
            return R(std::clock() - start) / R(CLOCKS_PER_SEC);
        };
        // The slices alone, as many as the closed shell makes at most.
        const SpinSpace<R>& c = closed.spins[0];
        const Coefficient<R> holes{c.occupied.view(), hole}, particles{c.virtuals.view(), particle};
        std::vector<R> slice(static_cast<std::size_t>(v * v * v)),
            work(static_cast<std::size_t>(backend.hole_slice_workspace(v, v, v)));
        const Index slices = (o - 1) + o * (o - 1) / 2 + (o + 1) * o * (o - 1) / 6;
        std::cout << std::setprecision(4);
        for (int round = 0; round < 3; ++round) {
            cc::detail::TriplesParts<R> a, b;
            const R alone = seconds([&] {
                for (Index k = 0; k < slices; ++k) {
                    backend.hole_slice(alpha, beta, particles, particles, particles, holes, k % o,
                                       slice, work);
                }
            });
            const auto timed = [&](const ReferenceSpace<R>& space, const Amplitudes<R>& at,
                                   cc::detail::TriplesParts<R>& to) {
                const Index limit = cc::detail::triples_plan(space, n);
                return seconds(
                    [&] { to = cc::detail::evaluate_triples<R>(space, backend, at, limit, {}); });
            };
            const R one = timed(closed, t, a), two = timed(blocks, p.t, b);
            std::cout << "n " << n << " o " << o << ": closed shell " << one << " s, of which "
                      << slices << " slices " << alone << " s; spin blocks " << two
                      << " s; peak bytes " << a.peak_bytes << " and " << b.peak_bytes
                      << "; relative difference "
                      << math::abs(R((a.correction - b.correction) / b.correction)) << '\n';
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

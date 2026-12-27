// Prints the times and the heap of the densities of the second-order energy beside those of
// the energy, recorded in docs/verification/mp2-gradients.md; not a test. It replaces
// operator new.
#include "molecule.hpp"

#include "mahoqc/posthf/mp2_densities.hpp"

#include <chrono>
#include <cstdlib>
#include <new>

namespace {
// The bytes held on the heap and their maximum. Every block carries its size in front.
std::size_t live = 0, most = 0;
constexpr std::size_t header = alignof(std::max_align_t);
} // namespace

void* operator new(std::size_t size) {
    void* const start = size < std::size_t{1} << 48 ? std::malloc(size + header) : nullptr;
    if (start == nullptr)
        throw std::bad_alloc();
    *static_cast<std::size_t*>(start) = size;
    live += size;
    most = std::max(most, live);
    return static_cast<unsigned char*>(start) + header;
}
void operator delete(void* pointer) noexcept {
    if (pointer != nullptr) {
        void* const start = static_cast<unsigned char*>(pointer) - header;
        live -= *static_cast<std::size_t*>(start);
        std::free(start);
    }
}
void operator delete(void* pointer, std::size_t) noexcept { operator delete(pointer); }

namespace {
using namespace mahoqc;
using cc::Formulation;
using cc::test::Molecular, cc::test::Recipe, cc::test::Setup;
using enum scf::Method;
using posthf::KeptAmplitudes;

Recipe recipe(std::string_view name) {
    if (name == "water")
        return cc::test::water_recipe("1.43", "1.11");
    return {"ethane",
            {{"C", {"0", "0", "1.45"}},
             {"C", {"0", "0", "-1.45"}},
             {"H", {"1.92", "0", "2.2"}},
             {"H", {"-0.96", "1.6627687752661222", "2.2"}},
             {"H", {"-0.96", "-1.6627687752661222", "2.2"}},
             {"H", {"-1.92", "0", "-2.2"}},
             {"H", {"0.96", "1.6627687752661222", "-2.2"}},
             {"H", {"0.96", "-1.6627687752661222", "-2.2"}}},
            {},
            0,
            9,
            9,
            rhf};
}

struct Cost {
    long milliseconds;
    std::size_t heap;
};
template <typename Action> Cost cost(Action&& action) {
    const std::size_t before = live;
    most = live;
    const auto start = std::chrono::steady_clock::now();
    action();
    const auto stop = std::chrono::steady_clock::now();
    return {std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count(),
            most - before};
}
} // namespace

// Usage: measure_mp2_densities DATA_DIRECTORY water|ethane BASIS
int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        basis::DataLocation library;
        library.environment_value = argc > 3 ? argv[1] : "";
        const Recipe r = recipe(argc > 3 ? argv[2] : "");
        for (const scf::Method method : {rhf, uhf, rohf}) {
            const Molecular<Binary64> m(r, Setup{method, 0, false, Formulation::spin_orbital,
                                                 &library, argc > 3 ? argv[3] : "sto-3g"});
            const posthf::Mp2Reference<Binary64> borrowed{m.problem, m.result, m.options};
            const Index core = r.name == "water" ? 1 : 2;
            const auto print = [&](const char* what, const Cost& c, Index planned) {
                std::cout << r.name << ' '
                          << (method == rhf   ? "rhf"
                              : method == uhf ? "uhf"
                                              : "rohf")
                          << " K " << m.problem.overlap.rows() << ' ' << what << ": "
                          << c.milliseconds << " ms, heap " << c.heap / 1024 << " KiB, planned "
                          << planned / 1024 << " KiB\n";
            };
            std::optional<posthf::SpinReference<Binary64>> ref;
            print("reference",
                  cost([&] { ref = posthf::make_spin_reference<Binary64>(borrowed, core); }), 0);
            for (int repeat = 0; repeat < 2; ++repeat) {
                Index planned = 0;
                const Cost energy = cost([&] {
                    planned = posthf::mp2<Binary64>(borrowed, {core}).plan.peak_payload_bytes;
                });
                print("energy", energy, planned);
                for (const auto kept : {KeptAmplitudes::none, KeptAmplitudes::active})
                    print(kept == KeptAmplitudes::none ? "densities" : "densities, t kept",
                          cost([&] {
                              static_cast<void>(
                                  posthf::mp2_densities<Binary64>(*ref, m.problem, {kept, 4096}));
                          }),
                          plan_mp2_densities(*ref, kept).peak_bytes);
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

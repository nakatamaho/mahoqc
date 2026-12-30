// The memory plan, the counter, and what an evaluation really holds. This program
// replaces operator new and delete. See docs/design/cc.md, "Memory".
#include "../src/connected.hpp"
#include "../src/evaluate.hpp"
#include "../src/triples.hpp"
#include "../src/triples_gradient.hpp"
#include "closed_model.hpp"
#include "solver_model.hpp"

#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/cc/densities.hpp"
#include "mahoqc/cc/density_matrices.hpp"
#include "mahoqc/cc/gradient_checks.hpp"
#include "mahoqc/cc/gradient_plan.hpp"
#include "mahoqc/cc/multipliers.hpp"
#include "mahoqc/cc/pair_weights.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <new>
#include <optional>

namespace {
std::size_t allocations = 0;
// The bytes that were asked for and not yet returned, and their maximum. This
// program has one thread, and nothing here allocates.
std::size_t requested = 0, most_requested = 0;

struct Header { // directly before each object
    void* base;
    std::size_t size;
};
void* take(std::size_t size, std::size_t alignment = alignof(std::max_align_t)) {
    ++allocations;
    alignment = std::max(alignment, alignof(Header));
    const std::size_t extra = sizeof(Header) + alignment;
    if (size > std::numeric_limits<std::size_t>::max() - extra) {
        throw std::bad_alloc();
    }
    void* const base = std::malloc(size + extra);
    if (base == nullptr) {
        throw std::bad_alloc();
    }
    const std::uintptr_t start = reinterpret_cast<std::uintptr_t>(base) + sizeof(Header);
    const std::size_t skip = (alignment - start % alignment) % alignment;
    unsigned char* const p = static_cast<unsigned char*>(base) + sizeof(Header) + skip;
    ::new (static_cast<void*>(p - sizeof(Header))) Header{base, size};
    requested += size;
    most_requested = std::max(most_requested, requested);
    return p;
}
void give(void* p) noexcept {
    if (p != nullptr) {
        const Header h =
            *reinterpret_cast<const Header*>(static_cast<unsigned char*>(p) - sizeof(Header));
        requested -= h.size;
        std::free(h.base);
    }
}
} // namespace

void* operator new(std::size_t size) { return take(size); }
void* operator new[](std::size_t size) { return take(size); }
void* operator new(std::size_t size, std::align_val_t a) { return take(size, std::size_t(a)); }
void* operator new[](std::size_t size, std::align_val_t a) { return take(size, std::size_t(a)); }
void operator delete(void* p) noexcept { give(p); }
void operator delete[](void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t) noexcept { give(p); }
void operator delete(void* p, std::align_val_t) noexcept { give(p); }
void operator delete[](void* p, std::align_val_t) noexcept { give(p); }
void operator delete(void* p, std::size_t, std::align_val_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t, std::align_val_t) noexcept { give(p); }

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using cc::detail::CcsdPlan, cc::detail::Counter, cc::detail::plan_closed_shell,
    cc::detail::plan_spin_blocks, cc::detail::plan_triples_closed_shell,
    cc::detail::plan_triples_spin_blocks, cc::detail::check_triples, cc::detail::triples;

// What a refusal may ask for beyond what is held: its messages and the function objects
// of the test, but no array.
constexpr Index refusal_bytes = 512;
Index largest_refusal = 0; // seen
// The bytes that action(), which is refused, asks for at most at one time.
template <typename Action> void small_refusal(const std::string& what, Action&& action) {
    const std::size_t before = requested;
    most_requested = requested;
    action();
    const Index asked = static_cast<Index>(most_requested - before);
    largest_refusal = std::max(largest_refusal, asked);
    check(asked <= refusal_bytes,
          what + ": refused after asking for " + std::to_string(asked) + " bytes");
}

void expect(Index found, Index wanted, const std::string& what) {
    check(found == wanted,
          what + ": " + std::to_string(found) + " instead of " + std::to_string(wanted));
}

// Numbers of docs/design/cc.md, "Memory", and others made by hand from its rows.
void plans() {
    struct Row {
        Index n, alpha, beta, diis, bytes, history;
    };
    for (const Row& r : {Row{60, 9, 7, 8, 74583296, 31482496}, Row{24, 5, 4, 8, 3365224, 1360000},
                         Row{24, 2, 0, 8, 496064, 35200}, Row{3, 3, 2, 8, 4232, 256},
                         Row{60, 9, 7, 0, 43100800, 0}, Row{60, 9, 7, 1, 43100800, 0},
                         Row{60, 9, 7, 2, 50971424, 7870624}, Row{24, 2, 0, 1, 460864, 0},
                         Row{24, 5, 5, 8, 3911080, 1617280}, Row{60, 8, 8, 8, 73451008, 31762432},
                         Row{100, 10, 10, 8, 342716800, 150048000}, Row{24, 5, 5, 0, 2293800, 0}}) {
        const std::string what = "plan " + std::to_string(r.n) + ' ' + std::to_string(r.alpha) +
                                 ' ' + std::to_string(r.beta) + ' ' + std::to_string(r.diis);
        const CcsdPlan plan =
            plan_spin_blocks(r.n, {r.alpha, r.n - r.alpha}, {r.beta, r.n - r.beta}, r.diis);
        expect(plan.bytes(cc::detail::element_bytes<Binary64>()), r.bytes, what);
        expect(plan.history * 8, r.history, what + " history");
        expect(plan.bytes(cc::detail::element_bytes<Binary32>()), r.bytes / 2, what + " binary32");
        expect(plan.bytes(cc::detail::element_bytes<ComplexBinary64>()), 2 * r.bytes,
               what + " complex");
        const CcsdPlan turned =
            plan_spin_blocks(r.n, {r.beta, r.n - r.beta}, {r.alpha, r.n - r.alpha}, r.diis);
        expect(turned.bytes(8), r.bytes, what + " exchanged spins");
    }
    for (const Row& r : {Row{24, 5, 5, 8, 1466224, 595840}, Row{60, 8, 8, 8, 26924800, 11155456},
                         Row{100, 10, 10, 8, 124907200, 52012800}, Row{24, 5, 5, 0, 870384, 0},
                         Row{24, 5, 5, 1, 870384, 0}}) {
        const CcsdPlan plan = plan_closed_shell(r.n, {r.alpha, r.n - r.alpha}, r.diis);
        expect(plan.bytes(8), r.bytes, "closed-shell plan " + std::to_string(r.n));
        expect(plan.history * 8, r.history, "closed-shell history " + std::to_string(r.n));
    }
    // By hand from the rows: o, v = 2, 1 and 1, 2 with n = 4, so x = 2, 2 and S = 12.
    const auto small = plan_spin_blocks(4, {2, 1}, {1, 2}, 0);
    const Index oovv = 4 * 1 + 4 * 4 + 1 * 1 + 1 * 4, ooov = 4 * 2 + 4 * 2 + 1 * 2 + 1 * 2;
    const Index rings = (4 + 4 + 4 * 4) + (4 + 4 + 1 * 1);
    expect(small.arrays, 8 + 24 + 24 + 16 + oovv + rings + ooov + (16 + 1 + 4) + 320, "small plan");
    expect(small.phase, 128, "small plan: phase");
    // o = v = 5 with n = 10: x = 25, and 15 pairs of holes with i = j included, so
    // the ladder needs 2 * 15 * 100.
    const auto closed = plan_closed_shell(10, {5, 5}, 0);
    expect(closed.arrays, 50 + 8 * 625 + 625 + 625 + 1000, "small closed-shell plan");
    expect(closed.phase, 3000, "small closed-shell plan: phase");
    expect(cc::detail::element_bytes<Binary64>(), 8, "stored size of binary64");
    expect(cc::detail::element_bytes<ComplexBinary32>(), 8, "stored size, complex binary32");
    expect(cc::detail::element_bytes<ComplexBinary64>(), 16, "stored size, complex binary64");
    // The three phases, each once the largest: 2 n^3, 2 b n^2 only when b > n, 3 q^2.
    expect(plan_spin_blocks(20, {10, 1}, {10, 1}, 0).phase, 2 * 32 * 20 * 20, "ladder phase");
    expect(plan_spin_blocks(20, {5, 1}, {5, 1}, 0).phase, 2 * 25 * 20 * 20, "short batch");
    expect(plan_spin_blocks(6, {3, 1}, {1, 5}, 0).phase, 3 * 15 * 15, "ring phase of mixed spins");
    // An empty problem holds its matrices only.
    expect(plan_spin_blocks(3, {0, 3}, {0, 3}, 8).arrays, 180, "no electrons");
#if defined(MAHOQC_ENABLE_MPFR)
    check(cc::detail::element_bytes<MultiPrecision>() > 256 / 8, "stored size of mpfr");
#endif
}

// The triples: the numbers of docs/design/cc.md and others made by hand from the rows.
void triples_plans() {
    struct Row {
        Index n;
        OrbitalCounts alpha, beta;
        Index bytes;
    };
    for (const Row& r :
         {Row{24, {5, 19}, {5, 19}, 1263040}, Row{60, {8, 52}, {8, 52}, 22196224},
          Row{100, {10, 90}, {10, 90}, 106030400}, Row{60, {9, 51}, {7, 53}, 22416528},
          Row{24, {5, 19}, {4, 20}, 1230464}, Row{24, {3, 21}, {0, 24}, 826416},
          Row{12, {4, 6}, {2, 9}, 113400}, Row{24, {2, 22}, {0, 24}, 0}, Row{3, {3, 0}, {2, 1}, 0},
          Row{9, {1, 8}, {1, 8}, 0}, Row{9, {8, 1}, {8, 1}, 0}}) {
        const std::string what = "triples plan " + std::to_string(r.n) + ' ' +
                                 std::to_string(r.alpha.occupied) + ' ' +
                                 std::to_string(r.beta.occupied);
        expect(8 * plan_triples_spin_blocks(r.n, r.alpha, r.beta), r.bytes, what);
        expect(8 * plan_triples_spin_blocks(r.n, r.beta, r.alpha), r.bytes, what + " exchanged");
    }
    for (const auto& [n, o, bytes] : {std::array<Index, 3>{24, 5, 760656},
                                      {60, 8, 13478400},
                                      {100, 10, 65479200},
                                      {24, 1, 0},
                                      {24, 23, 0}}) {
        expect(8 * plan_triples_closed_shell(n, {o, n - o}), bytes,
               "closed-shell triples plan " + std::to_string(n));
    }
    // o, v = 2, 3 and 1, 2 with n = 6: x = 6, 2 and S = 52; one block, mixed, with the
    // slices 2 * 27 and 2 * 12, the third one, two numerators and the largest buffer.
    expect(plan_triples_spin_blocks(6, {2, 3}, {1, 2}),
           8 + 2 * 52 + (4 + 1) * 8 + (54 + 24 + 54 + 27) + 432 + 720, "small triples plan");
    for (const Index o : {Index{60000}, Index{4000000000}, std::numeric_limits<Index>::max()}) {
        refuses([&] { plan_triples_spin_blocks(1, {o, o}, {0, 0}); }, "");
        refuses([&] { plan_triples_spin_blocks(1, {2, 2}, {o, o}); }, "");
        refuses([&] { plan_triples_closed_shell(1, {o, o}); }, "");
    }
}

// Sizes beyond Index are refused, at each place where one can arise.
void overflow() {
    const Index huge = std::numeric_limits<Index>::max();
    for (const Index o : {Index{60000}, Index{4000000000}, huge}) {
        const auto counts = OrbitalCounts{o, o};
        refuses([&] { plan_spin_blocks(1, counts, {0, 0}, 0); }, "");
        refuses([&] { plan_spin_blocks(1, {0, 0}, counts, 8); }, "");
        refuses([&] { plan_closed_shell(1, counts, 0); }, "");
    }
    refuses([&] { plan_spin_blocks(3000000000, {1, 1}, {1, 1}, 0); }, "");
    // The elements fit, their bytes do not.
    const CcsdPlan plan = plan_spin_blocks(1000000, {1, 1}, {1, 1}, 0);
    plan.bytes(4);
    refuses([&] { plan.bytes(8); }, "");
}

void counter() {
    { // Equality is accepted, one byte less is refused before anything is allocated.
        Counter accepted(1000, 1000);
        const std::size_t before = allocations;
        bool refused = false;
        std::size_t made = 0;
        try {
            Counter small(1000, 999);
            const cc::detail::Array<Binary64> never(small, 1);
        } catch (const Error& e) {
            made = allocations - before;
            const std::string message = e.what();
            refused = e.kind() == ErrorKind::invalid_input && e.location() == "cc.memory_mib" &&
                      message.find("1000 bytes") != std::string::npos &&
                      message.find("999") != std::string::npos;
        }
        check(refused, "refusal: kind, place or message");
        check(made < 16, "refusal: arrays were made"); // the texts of the message only
    }
    Counter c(100, 1000);
    {
        const cc::detail::Array<Binary64> a(c, 4);
        expect(c.live(), 32, "live");
        cc::detail::Array<Binary32> b(c, 17);
        expect(c.live(), 100, "live, full");
        const std::size_t before = allocations;
        try {
            const cc::detail::Array<Binary32> beyond(c, 1);
            check(false, "an array beyond the plan");
        } catch (const Error& e) {
            check(e.kind() == ErrorKind::internal_error, "beyond the plan: kind");
        }
        check(allocations - before < 16, "beyond the plan: allocated");
        const cc::detail::Array<Binary32> moved(std::move(b));
        expect(c.live(), 100, "live after a move");
    }
    expect(c.live(), 0, "live at the end");
    expect(c.peak(), 100, "peak");
}

// The replaced operators themselves. Here and below the number is read before the
// call of check, whose text is an allocation too.
void operators() {
    const std::size_t before = requested;
    {
        struct alignas(64) Wide {
            unsigned char bytes[64];
        };
        const auto one = std::make_unique<Wide>();
        const auto several = std::make_unique<Wide[]>(3);
        const auto bytes = std::make_unique<unsigned char[]>(5);
        const std::size_t held = requested - before;
        check(reinterpret_cast<std::uintptr_t>(one.get()) % 64 == 0 &&
                  reinterpret_cast<std::uintptr_t>(several.get()) % 64 == 0,
              "operator new: alignment");
        check(held == 64 + 3 * 64 + 5, "operator new: requested bytes");
    }
    const bool returned = requested == before;
    check(returned, "operator delete: returned bytes");
    bool refused = false;
    try {
        // Read at run time: an optimizing compiler warns of a constant beyond the range.
        const volatile std::size_t size = std::numeric_limits<std::size_t>::max() - 8;
        ::operator delete(::operator new(size));
    } catch (const std::bad_alloc&) {
        refused = true;
    }
    const bool unchanged = requested == before;
    check(refused && unchanged, "operator new: a size beyond the range");
}

// What a call may request beside its arrays: the two function objects of a ladder
// request, 80 bytes with libstdc++. A square of n = 12 is nine times as large.
constexpr Index small_objects = 128;

// Asks a counter and operator new while the Fock matrix is formed.
template <RealScalar R> class FockPhase final : public Forwarding<R> {
  public:
    using View = linalg::ConstMatrixView<R>;
    FockPhase(const ContractionBackend<R>& inner, const Counter& counter)
        : Forwarding<R>(inner), counter_(counter) {}
    mutable Index live = -1;
    mutable std::size_t bytes = 0;

  private:
    void form_fock(View a, View b, linalg::MatrixView<R> fa, linalg::MatrixView<R> fb,
                   std::span<R> work) const override {
        live = counter_.live();
        bytes = requested;
        this->inner_.fock(a, b, fa, fb, work);
    }
    Index slice_elements(Index, Index, Index) const override { return 0; }
    void form_slice(Spin, Spin, View, View, View, View, std::span<R>, std::span<R>) const override {
        throw std::runtime_error("the residual asked for a slice");
    }
    const Counter& counter_;
};

// A reference of zeros; the sizes depend on the numbers of orbitals only.
template <RealScalar R> ReferenceSpace<R> empty_space(Index n, OrbitalCounts a, OrbitalCounts b) {
    ReferenceSpace<R> space;
    for (const auto& [s, counts] : {std::pair{alpha, a}, std::pair{beta, b}}) {
        auto& c = space.spin(s);
        const Index active = counts.occupied + counts.virtuals;
        c.occupied = linalg::Matrix<R>(n, counts.occupied);
        c.virtuals = linalg::Matrix<R>(n, counts.virtuals);
        c.fock = linalg::Matrix<R>(active, active);
        c.frozen_density = linalg::Matrix<R>(n, n);
    }
    return space;
}

// The Fock phase, below the peak of an evaluation, counted by hand: n = 4 and the
// o, v = 2, 1 and 1, 2 of the plans above, three orbitals of each spin.
template <RealScalar R> void fock_phase() {
    const OrbitalCounts a{2, 1}, b{1, 2};
    const linalg::Matrix<R> h(4, 4);
    const std::vector<R> eri(256);
    const AoBackend<R> inner(h.view(), eri);
    const auto space = empty_space<R>(4, a, b);
    const CcsdPlan plan = plan_spin_blocks(4, a, b, 0);
    Counter c(plan.bytes(8), plan.bytes(8));
    const FockPhase<R> backend(inner, c);
    const Amplitudes<R> t(a, b);
    Amplitudes<R> omega(a, b);
    // C, f and the frozen density; t and omega.
    const Index reference = 2 * (4 * 3 + 3 * 3 + 4 * 4), amplitudes = 2 * (4 + 12);
    const Counter::Charge held(c, (reference + amplitudes) * 8);
    const std::size_t before = requested;
    cc::detail::evaluate<R>(space, backend, t, omega, c);
    const bool returned = requested == before;
    const Index dressed = 2 * (2 * 4 * 3 + 3 * 3); // X, Y and f
    const Index blocks = 24 + 16 + (4 + 16 + 1 + 4) + (8 + 8 + 2 + 2) + (16 + 1 + 4);
    const Index rings = (4 + 4 + 4 * 4) + (4 + 4 + 1 * 1);
    const Index phase = 5 * 16; // two densities, two results and the workspace
    const Index made = (dressed + blocks + rings + phase) * 8;
    expect(backend.live, (reference + amplitudes) * 8 + made, "Fock phase: counter");
    const Index allocated = static_cast<Index>(backend.bytes - before);
    expect(allocated, made, "Fock phase: requested");
    check(returned, "Fock phase: something is left");
}

// The peak of an evaluation. With n active orbitals per spin the reference and
// the dressed matrices are 12 n^2 of the 20 n^2 elements in the three phases.
template <RealScalar R>
void live(Index n, OrbitalCounts a, OrbitalCounts b, const std::string& largest) {
    const linalg::Matrix<R> h(n, n);
    const std::vector<R> eri(static_cast<std::size_t>(n * n * n * n));
    const AoBackend<R> backend(h.view(), eri);
    const auto space = empty_space<R>(n, a, b);
    const Index bytes = cc::detail::element_bytes<R>();
    const CcsdPlan plan = plan_spin_blocks(n, a, b, 0);
    Counter c(plan.bytes(bytes), plan.bytes(bytes));
    const Amplitudes<R> t(a, b);
    Amplitudes<R> omega(a, b);
    Index held = 0;
    {
        const Counter::Charge one(c, cc::detail::held_bytes(space)),
            two(c, cc::detail::held_bytes(t)), three(c, cc::detail::held_bytes(omega));
        held = c.live();
        cc::detail::evaluate(space, backend, t, omega, c);
        expect(c.live(), held, largest + ": something is left");
    }
    expect(c.live(), 0, largest + ": live at the end");

    const Index active = a.occupied + a.virtuals;
    check(active == n && b.occupied + b.virtuals == n, "live: full spaces are assumed");
    const Index arrays = plan.arrays - 8 * n * n;
    Index block = 0;
    const auto shape = [&](OrbitalCounts x, OrbitalCounts y) {
        using Shapes = typename ContractionBackend<R>::Shapes;
        for (const Shapes& k :
             {Shapes{{{x.occupied, hole},
                      {x.virtuals, particle},
                      {y.occupied, hole},
                      {y.virtuals, particle}}},
              Shapes{{{x.virtuals, particle},
                      {x.occupied, hole},
                      {y.virtuals, particle},
                      {y.occupied, hole}}},
              Shapes{
                  {{x.occupied, hole}, {x.occupied, hole}, {y.occupied, hole}, {y.occupied, hole}}},
              Shapes{{{x.occupied, hole},
                      {x.virtuals, particle},
                      {y.virtuals, particle},
                      {y.occupied, hole}}},
              Shapes{{{x.occupied, hole},
                      {x.occupied, hole},
                      {y.virtuals, particle},
                      {y.virtuals, particle}}},
              Shapes{{{x.occupied, hole},
                      {x.occupied, hole},
                      {y.occupied, hole},
                      {y.virtuals, particle}}}}) {
            block = std::max(block, backend.block_workspace(k));
        }
    };
    for (const auto& x : {a, b}) {
        for (const auto& y : {a, b}) {
            shape(x, y);
        }
    }
    Index ladder = 0;
    const auto pairs = [&](OrbitalCounts x, OrbitalCounts y, Index number) {
        if (number > 0 && x.virtuals * y.virtuals > 0) {
            ladder = std::max(
                ladder, backend.pair_ladder_workspace({number, x.virtuals, y.virtuals, x.occupied,
                                                       x.virtuals, y.occupied, y.virtuals}));
        }
    };
    pairs(a, a, a.occupied * (a.occupied - 1) / 2);
    pairs(b, b, b.occupied * (b.occupied - 1) / 2);
    pairs(a, b, a.occupied * b.occupied);
    const Index q = std::max({a.occupied * a.virtuals, b.occupied * b.virtuals,
                              a.occupied * b.virtuals, b.occupied * a.virtuals});
    const Index ring = 3 * q * q;
    const Index most = std::max({block, ladder, ring});
    check((most == block && largest == "transformation") ||
              (most == ladder && largest == "ladder") || (most == ring && largest == "ring"),
          "live: another phase is the largest one: " + largest);
    expect(c.peak(), (arrays + most) * bytes, largest + ": peak");
    // The public call, by the bytes it requests: its arrays without the reference
    // and the amplitudes of the caller, with omega once. An mpfr number has a part
    // of its own elsewhere.
    if (scalar_traits<R>::precision() <= 53) {
        const Index expected =
            (arrays + most) * bytes - cc::detail::held_bytes(space) - cc::detail::held_bytes(t);
        const std::size_t before = requested;
        most_requested = requested;
        {
            const auto result = residual(space, backend, t);
            const Index kept = static_cast<Index>(requested - before);
            check(kept >= cc::detail::held_bytes(t) &&
                      kept <= cc::detail::held_bytes(t) + small_objects,
                  largest + ": the call keeps more than omega");
        }
        const Index peak = static_cast<Index>(most_requested - before);
        const bool returned = requested == before;
        check(peak >= expected && peak <= expected + small_objects,
              largest + ": requested " + std::to_string(peak) + " bytes, planned " +
                  std::to_string(expected));
        check(returned, largest + ": bytes that are not returned");
    }
    // The transformation and the ring fill their row; the ladder also has its projection.
    check(most <= plan.phase + n * n, largest + ": phase");
    if (largest == "ring") {
        expect(most, plan.phase, "ring: the row of the plan");
    }
}
// The closed shell: the same two instants, by hand. All orbitals are active.
template <RealScalar R> void closed_shell(Index n, Index o, const std::string& largest) {
    const Index v = n - o, x = o * v, bytes = cc::detail::element_bytes<R>();
    const linalg::Matrix<R> h(n, n);
    const std::vector<R> eri(static_cast<std::size_t>(n * n * n * n));
    const AoBackend<R> inner(h.view(), eri);
    ReferenceSpace<R> space = empty_space<R>(n, {o, v}, {0, 0});
    space.spins[1] = {};
    space.closed_shell = true;
    const CcsdPlan plan = plan_closed_shell(n, {o, v}, 0);
    Counter c(plan.bytes(bytes), plan.bytes(bytes));
    const FockPhase<R> backend(inner, c);
    const Amplitudes<R> t(OrbitalCounts{o, v});
    Amplitudes<R> omega(OrbitalCounts{o, v});
    // One set of C, f and the frozen density.
    const Index reference = 3 * n * n * bytes, amplitudes = 2 * (x + x * x) * bytes;
    expect(cc::detail::held_bytes(space), reference, "closed shell: the reference once");
    expect(cc::detail::held_bytes(t), amplitudes / 2, "closed shell: amplitudes");
    const Index integrals = 4 * x * x + o * o * x + o * o * o * o, rings = 2 * x * x;
    const Index most = largest == "ring" ? 2 * x * x
                       : largest == "ladder"
                           ? 2 * std::min(Index{32}, o * (o + 1) / 2) * n * n + n * n
                           : n * n * (n + std::max(o, v)); // 2 n^3 in the plan
    const Index peak = (3 * n * n + integrals + rings + most) * bytes;
    {
        const Counter::Charge held(c, reference + amplitudes);
        const std::size_t before = requested;
        most_requested = requested;
        cc::detail::evaluate<R>(space, backend, t, omega, c);
        const bool returned = requested == before;
        const Index asked = static_cast<Index>(most_requested - before);
        const Index in_fock = static_cast<Index>(backend.bytes - before);
        check(returned, "closed shell: something is left");
        // X, Y and f; the density, two results and the workspace.
        const Index fock = (3 * n * n + integrals + rings + 4 * n * n) * bytes;
        expect(backend.live, reference + amplitudes + fock, "closed shell: Fock phase");
        expect(in_fock, fock, "closed shell: Fock phase, requested");
        expect(c.peak(), reference + amplitudes + peak, "closed shell: peak, " + largest);
        check(asked >= peak && asked <= peak + small_objects,
              "closed shell: requested " + std::to_string(asked) + " bytes, planned " +
                  std::to_string(peak));
    }
    expect(c.live(), 0, "closed shell: live at the end");
    check(c.peak() <= plan.bytes(bytes), "closed shell: within the plan");
    // The public call holds omega itself, within the same plan.
    const std::size_t before = requested;
    most_requested = requested;
    const auto result = residual(space, inner, t);
    const Index asked = static_cast<Index>(most_requested - before);
    check(asked >= peak + amplitudes / 2 && asked <= peak + amplitudes / 2 + small_objects,
          "closed shell: the public call");
}

// The triples of a reference of zeros with levels -1 and 1: the arrays by hand, the
// counter, what operator new was asked for, and the limit at the plan and below it.
template <RealScalar R>
void live_triples(Index n, OrbitalCounts a, OrbitalCounts b, bool closed, const std::string& what) {
    const Index bytes = cc::detail::element_bytes<R>();
    const linalg::Matrix<R> h(n, n);
    const std::vector<R> eri(static_cast<std::size_t>(n * n * n * n));
    const AoBackend<R> backend(h.view(), eri);
    auto space = empty_space<R>(n, a, closed ? OrbitalCounts{0, 0} : b);
    if (closed) {
        space.spins[1] = {};
        space.closed_shell = true;
    }
    for (auto& c : space.spins) {
        const auto [o, v] = c.counts();
        c.energies = linalg::Vector<R>(o + v);
        for (Index p = 0; p < o + v; ++p) {
            c.energies(p) = R(p < o ? -1 : 1);
        }
    }
    const Amplitudes<R> t = closed ? Amplitudes<R>(a) : Amplitudes<R>(a, b);
    const Index plan = cc::detail::triples_plan(space, n);
    // Held to the end: the reference, t, the blocks and one workspace.
    const Index x = a.occupied * a.virtuals, y = b.occupied * b.virtuals;
    const auto own = [n](OrbitalCounts c) -> Index {
        const Index m = c.occupied + c.virtuals;
        return n * m + m * m + n * n;
    };
    const auto cubic = [](OrbitalCounts c) -> Index { return c.occupied * c.occupied; };
    const Index held =
        closed ? own(a) + x + x * x : own(a) + own(b) + x + y + x * x + y * y + x * y;
    Index made =
        closed ? x * x + cubic(a) * x : x * x + y * y + x * y + (cubic(a) + cubic(b)) * (x + y);
    Index work = 0, largest = 0;
    using Shapes = typename ContractionBackend<R>::Shapes;
    const auto last =
        closed ? std::vector{std::pair{a, a}}
               : std::vector{std::pair{a, a}, std::pair{a, b}, std::pair{b, a}, std::pair{b, b}};
    for (const auto& [c, d] : last) {
        work = std::max({work,
                         backend.block_workspace(Shapes{{{c.occupied, hole},
                                                         {c.virtuals, particle},
                                                         {d.occupied, hole},
                                                         {d.virtuals, particle}}}),
                         backend.block_workspace(Shapes{{{c.occupied, hole},
                                                         {c.occupied, hole},
                                                         {d.occupied, hole},
                                                         {d.virtuals, particle}}}),
                         // No slice is made for a block without a triple.
                         c.occupied * d.occupied == 0
                             ? Index{0}
                             : backend.hole_slice_workspace(c.virtuals, c.virtuals, d.virtuals)});
    }
    const Index longest = std::max(a.occupied, b.occupied) * std::max(a.virtuals, b.virtuals);
    if (closed) {
        largest = 6 * a.virtuals * a.virtuals * a.virtuals + x;
    }
    for (std::size_t k = 0; !closed && k < 4; ++k) {
        const auto [c, d] = last[k];
        const Index v = c.virtuals, w = d.virtuals;
        if (k == 0 || k == 3) {
            if (c.occupied > 2 && v > 2) {
                largest = std::max(largest, 6 * v * v * v + c.occupied * v);
            }
        } else if (c.occupied > 1 && v > 1 && d.occupied > 0 && w > 0) { // five slices
            largest = std::max(largest,
                               2 * v * v * v + 2 * v * w * w + v * v * w + 3 * v * v * w + longest);
        }
    }
    made += work + largest;
    {
        const std::size_t before = requested;
        most_requested = requested;
        const auto r = cc::detail::evaluate_triples<R>(space, backend, t, plan, {});
        const bool returned = requested == before;
        const Index asked = static_cast<Index>(most_requested - before);
        check(returned, what + ": something is left");
        expect(r.peak_bytes, (held + made) * bytes, what + ": peak");
        check(r.peak_bytes <= plan, what + ": beyond the plan");
        if (scalar_traits<R>::precision() <= 53) {
            check(asked >= made * bytes && asked <= made * bytes + small_objects,
                  what + ": requested " + std::to_string(asked) + " bytes, planned " +
                      std::to_string(made * bytes));
        }
    }
    const std::size_t before = allocations;
    std::size_t refused = 0;
    small_refusal(what, [&] {
        try {
            cc::detail::evaluate_triples<R>(space, backend, t, plan - 1, {});
        } catch (const Error& e) {
            refused = allocations - before;
            check(e.kind() == ErrorKind::invalid_input && e.location() == "cc.memory_mib",
                  what + ": refusal");
        }
    });
    check(refused > 0 && refused < 16, what + ": refused after allocating");
}

// One run: what is left of CCSD when the triples start, the order of the refusal and
// the numbers at the limit.
void run_with_triples() {
    using R = Real64;
    Chain<R> c(8, 3, 2, false);
    SolverOptions<R> o{};
    o.residual = o.energy_change = parse_decimal<R>("1e-9");
    o.max_iterations = 60;
    const auto need = check_triples(c.space, c.backend, o);
    expect(need.ccsd_bytes, plan_spin_blocks(8, {3, 5}, {2, 6}, 8).bytes(8), "run: CCSD");
    expect(need.triples_bytes, 8 * plan_triples_spin_blocks(8, {3, 5}, {2, 6}), "run: triples");
    check(need.ccsd_bytes > need.triples_bytes, "run: CCSD needs more here");
    std::size_t before = requested;
    const auto s = solve(c.space, c.backend, o);
    const Index kept = static_cast<Index>(requested - before);
    const Index amplitudes = cc::detail::held_bytes(s.amplitudes);
    const Index rows = static_cast<Index>(s.history.capacity() * sizeof(SolverIteration<R>));
    check(kept <= amplitudes + rows + small_objects, "run: CCSD left more than the amplitudes");
    const auto r = triples(c.space, c.backend, s, o);
    check(r.peak_bytes <= r.planned_bytes, "run: peak");
    o.memory_limit = need.ccsd_bytes;
    check(triples(c.space, c.backend, s, o).correction == r.correction, "run: another number");
    o.memory_limit = need.ccsd_bytes - 1;
    before = allocations;
    std::size_t made = 0;
    small_refusal("run", [&] {
        try {
            check_triples(c.space, c.backend, o);
        } catch (const Error& e) {
            made = allocations - before;
            const std::string_view message = e.what();
            check(e.kind() == ErrorKind::invalid_input && e.location() == "cc.memory_mib" &&
                      message.find(std::to_string(need.ccsd_bytes)) != std::string_view::npos &&
                      message.find(std::to_string(need.triples_bytes)) != std::string_view::npos,
                  "run: refusal");
        }
    });
    check(made > 0 && made < 24, "run: refused after allocating");
}

// Few electrons and many particles: the triples need more than CCSD without a history.
// They are refused before the iteration, not after it.
void triples_need_more(bool closed) {
    using R = Real64;
    const Index n = 24;
    const linalg::Matrix<R> h(n, n);
    const std::vector<R> eri(static_cast<std::size_t>(n * n * n * n));
    const AoBackend<R> backend(h.view(), eri);
    auto space = empty_space<R>(n, {2, 22}, closed ? OrbitalCounts{0, 0} : OrbitalCounts{2, 22});
    if (closed) {
        space.spins[1] = {};
        space.closed_shell = true;
    }
    for (auto& c : space.spins) {
        const auto [o, v] = c.counts();
        c.energies = linalg::Vector<R>(o + v);
        for (Index p = 0; p < o + v; ++p) {
            c.energies(p) = R(p < o ? -1 : 1);
        }
    }
    SolverOptions<R> o{};
    o.diis_size = 0;
    const auto need = check_triples(space, backend, o);
    check(need.triples_bytes > need.ccsd_bytes && need.ccsd_bytes > 0, "the triples need more");
    o.memory_limit = need.triples_bytes;
    check(check_triples(space, backend, o).triples_bytes == need.triples_bytes,
          "the triples need more: at the limit");
    o.memory_limit = need.triples_bytes - 1;
    small_refusal("the triples need more", [&] {
        fails([&] { check_triples(space, backend, o); }, ErrorKind::invalid_input,
              std::to_string(need.triples_bytes));
    });
}

// The phases of the gradient, M11 part B: docs/design/cc-gradients.md, "Memory plan". The
// weights of the triples, which other owners hold, by hand from the table.
Index full_weights(OrbitalCounts a, OrbitalCounts b) {
    const Index x = a.occupied * a.virtuals, y = b.occupied * b.virtuals;
    Index all = x * x + y * y + x * y;
    const auto add = [&](OrbitalCounts s, Index other) {
        all += (s.virtuals * s.virtuals + s.occupied * s.occupied) * other;
    };
    const auto equal = [](OrbitalCounts s) { return s.occupied > 2 && s.virtuals > 2; };
    const auto mixed = [](OrbitalCounts s, OrbitalCounts u) -> bool {
        return s.occupied > 1 && s.virtuals > 1 && u.occupied * u.virtuals > 0;
    };
    const bool any = mixed(a, b) || mixed(b, a);
    if (!any && !equal(a) && !equal(b)) {
        return 0;
    }
    if (equal(a) || mixed(a, b)) {
        add(a, x);
    }
    if (equal(b) || mixed(b, a)) {
        add(b, y);
    }
    if (any) {
        add(a, y);
        add(b, x);
    }
    return all;
}
void gradient_plans() {
    using cc::detail::GradientSizes, cc::detail::plan_densities, cc::detail::plan_multipliers;
    struct Row {
        Index n, alpha, beta, multipliers, densities;
    };
    // The exact bytes of the design: spin blocks, CCSD(T), order two, binary64.
    for (const Row& r : {Row{60, 9, 7, 118090424, 68461600}, Row{24, 5, 4, 4901520, 2713360},
                         Row{24, 2, 0, 537760, 495936}}) {
        const OrbitalCounts a{r.alpha, r.n - r.alpha}, b{r.beta, r.n - r.beta};
        const std::string what = "gradient plan " + std::to_string(r.n);
        const Index weights = full_weights(a, b);
        for (const GradientSizes& s :
             {GradientSizes{r.n, a, b, false}, GradientSizes{r.n, b, a, false}}) {
            expect(8 * (plan_multipliers(s, 8, weights > 0) + weights), r.multipliers, what);
            expect(8 * (plan_densities(s, weights > 0) + weights), r.densities,
                   what + ", densities");
        }
    }
    // CCSD, in hundredths of MiB: closed shell and equal spins.
    struct Table {
        Index n, o, closed_multipliers, closed_densities, multipliers, densities;
    };
    const auto hundredths = [](Index elements) -> Index {
        return (elements * 8 * 100 + (Index{1} << 19)) >> 20;
    };
    for (const Table& t : {Table{24, 5, 151, 66, 378, 145}, Table{60, 8, 2668, 1115, 6920, 2497},
                           Table{100, 10, 12309, 5105, 32098, 11454}}) {
        const OrbitalCounts c{t.o, t.n - t.o};
        const std::string what = "gradient table " + std::to_string(t.n);
        expect(hundredths(plan_multipliers({t.n, c, {}, true}, 8, false)), t.closed_multipliers,
               what + ", closed shell");
        expect(hundredths(plan_densities({t.n, c, {}, true}, false)), t.closed_densities,
               what + ", closed shell, densities");
        expect(hundredths(plan_multipliers({t.n, c, c, false}, 8, false)), t.multipliers, what);
        expect(hundredths(plan_densities({t.n, c, c, false}, false)), t.densities,
               what + ", densities");
    }
    // o = v = 2, n = 4, by hand: x = 4, amplitudes 20, history 2 * 2 (4 + 10), and the ring of
    // sixteen elements beside a transformation.
    expect(plan_multipliers({4, {2, 2}, {}, true}, 2, true),
           14 * 16 + 4 * 20 + 56 + 16 + 2 * 32 + 2 * 16 + 2 * 16 + (16 + 128), "small multipliers");
    expect(plan_densities({4, {2, 2}, {}, true}, false), 20 * 16 + 40 + 32 + 16 + 16 + (128 + 8),
           "small densities");
    refuses([] { plan_multipliers({1, {4000000000, 4000000000}, {}, true}, 0, false); }, "");
}

// Shells of one function but the last one, which has `last`.
std::vector<posthf::ShellRange> shells_with(Index n, Index last) {
    std::vector<posthf::ShellRange> out;
    for (Index first = 0; first < n - last; ++first) {
        out.push_back({first, 1});
    }
    out.push_back({n - last, last});
    return out;
}
// A reference of these numbers of active orbitals without a frozen one or a dropped mode; only
// shapes and counts are read.
template <RealScalar R>
GradientReference<R> shapes_of(Index n, OrbitalCounts a, OrbitalCounts b, bool closed) {
    GradientReference<R> r;
    r.active.space = empty_space<R>(n, a, closed ? OrbitalCounts{0, 0} : b);
    if (closed) {
        r.active.space.spins[1] = {};
        r.active.space.closed_shell = true;
    }
    r.full.method = closed ? scf::Method::rhf : scf::Method::uhf;
    r.full.spin_summed = closed;
    for (const OrbitalCounts& c : {a, b}) {
        if (closed && !r.full.spins.empty()) {
            break;
        }
        posthf::SpinOrbitals<R> s;
        s.coefficients = linalg::Matrix<R>(n, n);
        for (linalg::Matrix<R>* const m : {&s.fock, &s.density, &s.fock_ao}) {
            *m = linalg::Matrix<R>(n, n);
        }
        s.energies = linalg::Vector<R>(n);
        s.occupied = c.occupied;
        for (Index i = 0; i < c.occupied; ++i) {
            s.active.push_back(i);
        }
        r.full.spins.push_back(std::move(s));
    }
    return r;
}

// Every phase of plan_gradient() against the numbers of the design.
void whole_plans() {
    using enum GradientModel;
    using All = std::array<Index, 8>;
    const auto bytes = [](const GradientPlan& p) -> All {
        All out{};
        for (std::size_t i = 0; const auto& phase : p.phases()) {
            out[i++] = phase.bytes;
        }
        return out;
    };
    struct Row {
        Index n, alpha, beta;
        All bytes;
    };
    // The exact bytes: spin blocks, CCSD(T), order two, binary64, a last shell of five.
    for (const Row& r :
         {Row{60,
              9,
              7,
              {74583296, 82357024, 118090424, 88190816, 68461600, 61848904, 93464944, 141119008}},
          Row{24, 5, 4, {3365224, 3061880, 4901520, 3497824, 2713360, 2243856, 4161936, 4391632}},
          Row{24, 2, 0, {496064, 0, 537760, 476704, 495936, 81216, 1428288, 2225760}}}) {
        const auto shells = shells_with(r.n, 5);
        const GradientReference<Real64> ref =
            shapes_of<Real64>(r.n, {r.alpha, r.n - r.alpha}, {r.beta, r.n - r.beta}, false);
        const GradientPlan plan = plan_gradient<Real64>(ref, ccsd_t, 2, shells, 8);
        const All found = bytes(plan);
        for (std::size_t i = 0; i < found.size(); ++i) {
            expect(found[i], r.bytes[i],
                   "whole plan " + std::to_string(r.n) + ", " + std::string(plan.phases()[i].name));
        }
        const auto largest = plan.largest();
        expect(largest.bytes, std::ranges::max(r.bytes), "whole plan, largest");
        require_memory(plan, largest.bytes);
        fails([&] { require_memory(plan, largest.bytes - 1); }, ErrorKind::invalid_input,
              "CC " + std::string(largest.name) + " phase needs " + std::to_string(largest.bytes) +
                  " bytes and the limit is " + std::to_string(largest.bytes - 1));
        const GradientReference<Binary32> narrow =
            shapes_of<Binary32>(r.n, {r.alpha, r.n - r.alpha}, {r.beta, r.n - r.beta}, false);
        const All half = bytes(plan_gradient<Binary32>(narrow, ccsd_t, 2, shells, 8));
        for (std::size_t i = 0; i < half.size(); ++i) {
            expect(2 * half[i], found[i], "whole plan, binary32");
        }
    }
    // The table in hundredths of MiB, zero where a phase has no work: amplitudes to contraction,
    // order one; then order two.
    struct Table {
        Index n, o;
        bool closed;
        GradientModel model;
        All hundredths;
    };
    for (const Table& t :
         {Table{24, 5, true, ccsd, {140, 0, 151, 90, 66, 35, 121, 235}},
          Table{60, 8, true, ccsd, {2568, 0, 2668, 1636, 1115, 664, 1903, 8196}},
          Table{100, 10, true, ccsd, {11912, 0, 12309, 7570, 5105, 3099, 8672, 60793}},
          Table{24, 5, false, ccsd, {373, 0, 378, 240, 145, 105, 300, 310}},
          Table{60, 8, false, ccsd, {7005, 0, 6920, 4372, 2497, 1991, 4995, 9550}},
          Table{100, 10, false, ccsd, {32684, 0, 32098, 20230, 11454, 9295, 22879, 67066}},
          Table{24, 5, true, ccsd_t, {140, 94, 180, 112, 92, 57, 142, 270}},
          Table{60, 8, true, ccsd_t, {2568, 2106, 3381, 2217, 1737, 1245, 2483, 9206}},
          Table{100, 10, true, ccsd_t, {11912, 11617, 16396, 11038, 8801, 6566, 12140, 67042}},
          Table{24, 5, false, ccsd_t, {373, 255, 478, 320, 229, 185, 380, 442}},
          Table{60, 8, false, ccsd_t, {7005, 6125, 9507, 6564, 4729, 4182, 7186, 13460}},
          Table{
              100, 10, false, ccsd_t, {32684, 34941, 47206, 33482, 24935, 22548, 36132, 91442}}}) {
        const OrbitalCounts c{t.o, t.n - t.o};
        const auto ref = shapes_of<Real64>(t.n, c, c, t.closed);
        const auto shells = shells_with(t.n, 5);
        const All one = bytes(plan_gradient<Real64>(ref, t.model, 1, shells, 8)),
                  two = bytes(plan_gradient<Real64>(ref, t.model, 2, shells, 8));
        for (std::size_t i = 0; i < one.size(); ++i) {
            const Index found = i + 1 < one.size() ? one[i] : two[i];
            expect((found * 100 + (Index{1} << 19)) >> 20, t.hundredths[i],
                   "table " + std::to_string(t.n) + (t.closed ? " closed" : "") +
                       (t.model == ccsd ? " CCSD, " : " CCSD(T), ") + std::to_string(i));
        }
        expect(one.back(), 0, "table: order two that nobody asked for");
    }
    // Without an excitation only the packed matrix and its checks are left.
    for (const bool closed : {true, false}) {
        const auto ref = shapes_of<Real64>(6, {6, 0}, {6, 0}, closed);
        const auto shells = shells_with(6, 1);
        for (const Index order : {1, 2}) {
            const All found = bytes(plan_gradient<Real64>(ref, ccsd_t, order, shells, 8));
            for (std::size_t i = 0; i + 1 < found.size(); ++i) {
                expect(found[i], 0, "no excitation, a phase");
            }
            // 15 * 16 / 2 numbers of each equal spin and 36 * 37 / 2 of unlike ones.
            expect(found.back(), order == 1 ? 0 : 8 * (2 * 120 + 666 + 2 * 216),
                   "no excitation, order two");
        }
    }
    const auto ref = shapes_of<Real64>(6, {2, 4}, {2, 4}, false);
    const auto shells = shells_with(6, 1);
    const auto refused = [&](Index order, std::span<const posthf::ShellRange> s, Index diis) {
        fails([&] { (void)plan_gradient<Real64>(ref, ccsd, order, s, diis); },
              ErrorKind::internal_error, "cc gradient");
    };
    refused(3, shells, 8);
    refused(1, shells, 9);
    refused(1, std::span(shells).first(5), 8);
}

// The matrix of order two at its plan and one byte below, with full weights, and what operator new
// was asked for. The plan of the run, which counts the checks after it too, is not smaller.
template <RealScalar R>
void order_two(const Chain<R>& c, const GradientReference<R>& ref, GradientModel model,
               const Amplitudes<R>& t, const Amplitudes<R>& lambda,
               const ConnectedBlocks<R>& blocks, std::span<const posthf::ShellRange> shells,
               const std::string& what) {
    const auto& space = ref.active.space;
    const Index n = c.h.rows();
    std::optional<TriplesDerivative<R>> x;
    if (model == GradientModel::ccsd_t) {
        x.emplace(triples_derivative<R>(space, c.backend, t, WeightStorage::full, Index{1} << 40, 0,
                                        R(pass_limit_factor)));
    }
    const TriplesWeights<R>* const weights = x ? &x->weights : nullptr;
    linalg::Matrix<R> unit(n, n);
    const linalg::Matrix<R> none(n, n);
    scf::Orthogonalization<R> reduction;
    reduction.spectrum = linalg::Vector<R>(n);
    for (Index p = 0; p < n; ++p) {
        unit(p, p) = reduction.spectrum(p) = R(1);
    }
    reduction.x = unit.clone();
    const Index alphas = ref.full.spins.front().occupied, betas = ref.full.spins.back().occupied;
    const scf::ScfProblem<R> problem{unit,         c.h,    none,  c.span(c.w),
                                     {n, n, n, n}, alphas, betas, R(0)};
    const CcDensityMatrices<R> matrices(ref, problem, reduction);
    posthf::FrameDensities<R> d;
    for (std::size_t s = 0; s < ref.full.spins.size(); ++s) {
        d.spins.emplace_back(n, n);
    }
    const OrbitalCounts a = t.counts(alpha), b = t.counts(beta);
    const Index held = x ? x->weights.bytes() : 0, packed = posthf::packed_order_two_bytes<R>(n),
                least = cc::detail::has_excitation(t)
                            ? cc::detail::element_bytes<R>() *
                                      cc::detail::plan_filling({n, a, b, t.closed_shell()}) +
                                  held + packed
                            : packed;
    const auto fill = [&](Index limit) {
        return matrices.density_two(d, t, lambda, blocks, weights, limit);
    };
    const std::size_t before = requested;
    most_requested = requested;
    const auto first = fill(least);
    const Index asked = static_cast<Index>(most_requested - before),
                caller = cc::detail::has_excitation(t)
                             ? 2 * cc::detail::held_bytes(t) + blocks.bytes() + held
                             : 0;
    check(asked + caller <= least + 8192, what + ": order two requested " + std::to_string(asked) +
                                              " bytes, planned " + std::to_string(least - caller));
    const auto second = fill(Index{1} << 40);
    for (Index k = 0; k < first.values().size(); ++k) {
        check(first.values()(k) == second.values()(k), what + ": order two depends on the limit");
    }
    fails([&] { fill(least - 1); }, ErrorKind::invalid_input,
          "CC order-two phase needs " + std::to_string(least));
    const Index whole = plan_gradient<R>(ref, model, 2, shells, 8).order_two;
    check(least <= whole, what + ": order two beyond the plan of the run");
}

// The phases of one run at the bytes that the whole plan gives, with what each of them holds
// beside it, and the next smaller limit where it has one. Chosen by the plan: different phases
// are the largest.
template <RealScalar R>
std::string phases_of_a_run(Index n, OrbitalCounts a, OrbitalCounts b, bool closed, Index shell,
                            Index diis, GradientModel model) {
    const std::string what = "phases " + std::to_string(n) + ' ' + std::to_string(a.occupied) +
                             ' ' + std::to_string(b.occupied) + (closed ? " closed" : "");
    const Chain<R> c(n, a.occupied, b.occupied, false);
    auto ref = shapes_of<R>(n, a, b, closed);
    ref.active.space = closed ? reduced(c.space) : Chain<R>(n, a.occupied, b.occupied, false).space;
    const auto& space = ref.active.space;
    const auto shells = shells_with(n, shell);
    const GradientPlan plan = plan_gradient<R>(ref, model, 1, shells, diis);
    const auto below = [&](Index bytes, auto&& run) {
        run(bytes);
        fails([&] { run(bytes - 1); }, ErrorKind::invalid_input, std::to_string(bytes));
    };
    SolverOptions<R> o{};
    o.diis_size = diis;
    std::optional<Solution<R>> ccsd;
    below(plan.amplitudes, [&](Index limit) {
        o.memory_limit = limit;
        ccsd.emplace(solve<R>(space, c.backend, o));
    });
    const Amplitudes<R>& t = ccsd->amplitudes;
    std::optional<TriplesDerivative<R>> x;
    if (model == GradientModel::ccsd_t) {
        below(plan.triples, [&](Index limit) {
            x.emplace(triples_derivative<R>(space, c.backend, t, WeightStorage::averaged, limit, 0,
                                            R(pass_limit_factor)));
        });
    }
    const TriplesWeights<R>* const weights = x ? &x->weights : nullptr;
    const Index held = x ? x->weights.bytes() : 0;
    // The plan counts K with the size of the doubles, also where a block has no triple.
    const Index slack =
        x ? cc::detail::element_bytes<R>() *
                    cc::detail::triples_weight_elements(closed, a, b, WeightStorage::averaged) -
                held
          : 0;
    check(slack >= 0, what + ": weights beyond the plan");
    Amplitudes<R> lambda = closed ? Amplitudes<R>(a) : Amplitudes<R>(a, b);
    below(plan.multipliers - slack, [&](Index limit) {
        lambda = std::move(solve_multipliers<R>(space, c.backend, t, x ? &x->source : nullptr,
                                                {.diis_size = diis, .memory_limit = limit}, held)
                               .lambda);
    });
    if (x) {
        x->source = closed ? Amplitudes<R>(OrbitalCounts{0, 0}) : Amplitudes<R>({0, 0}, {0, 0});
    }
    {
        const std::size_t before = requested;
        most_requested = requested;
        residual_term<R>(space, c.backend, t, lambda);
        const Index caller = cc::detail::held_bytes(space) + 2 * cc::detail::held_bytes(t) + held;
        check(static_cast<Index>(most_requested - before) + caller <= plan.residual_check + 4096,
              what + ": the residual beyond its plan");
    }
    const auto blocks = connected_blocks<R>(space, t, lambda);
    expect(2 * cc::detail::held_bytes(t) + blocks.bytes() + held, plan.response - slack,
           what + ": what waits during the response");
    below(plan.densities - slack, [&](Index limit) {
        correlated_densities<R>(space, c.backend, t, lambda, blocks, x ? &*x : nullptr, limit, 0);
    });
    std::vector<R> first, second;
    const auto contract = [&](Index limit, std::vector<R>& all) {
        Index numbers = 0; // of all blocks; their copy is not counted below
        for (const auto& m : shells) {
            const Index k = m.first + m.size;
            numbers += m.size * k * k * k;
        }
        all.reserve(static_cast<std::size_t>(numbers));
        const std::size_t before = requested;
        most_requested = requested;
        PairWeights<R> pairs(space, t, lambda, blocks, weights, shells, limit);
        expect(pairs.plan().peak_bytes, plan.contraction - slack,
               what + ": plan of the contraction");
        Index buffer = 0;
        for (Index m = 0; m < std::ssize(shells); ++m) {
            pairs.begin(m);
            const auto [start, size] = shells[static_cast<std::size_t>(m)];
            const Index k = start + size;
            for (Index j = 0; j <= m; ++j) {
                const Index width = shells[static_cast<std::size_t>(j)].size;
                std::vector<R> block(static_cast<std::size_t>(size * width * k * k));
                pairs.fill(j, block);
                buffer = std::max(buffer, std::ssize(block));
                all.insert(all.end(), block.begin(), block.end());
            }
        }
        const Index caller =
            cc::detail::held_bytes(space) + 2 * cc::detail::held_bytes(t) + blocks.bytes() + held;
        const Index asked = static_cast<Index>(most_requested - before);
        check(pairs.peak_bytes() <= plan.contraction, what + ": the contraction beyond its plan");
        check(asked + caller <= plan.contraction + 16384,
              what + ": the contraction requested " + std::to_string(asked) + " bytes, planned " +
                  std::to_string(plan.contraction - caller));
        check(buffer > 0, what + ": no buffer");
    };
    contract(plan.contraction - slack, first);
    contract(Index{1} << 40, second);
    check(first == second, what + ": a weight depends on the limit");
    fails([&] { contract(plan.contraction - slack - 1, first); }, ErrorKind::invalid_input,
          "CC contraction phase needs " + std::to_string(plan.contraction - slack));
    order_two<R>(c, ref, model, t, lambda, blocks, shells, what);
    return std::string(plan.largest().name);
}
void whole_runs() {
    using enum GradientModel;
    std::vector<std::string> seen{
        phases_of_a_run<Real64>(8, {3, 5}, {2, 6}, false, 1, 8, ccsd_t),
        phases_of_a_run<Real64>(8, {3, 5}, {3, 5}, true, 1, 8, ccsd),
        phases_of_a_run<Real64>(8, {3, 5}, {3, 5}, true, 4, 0, ccsd_t),
        phases_of_a_run<Binary32>(8, {2, 6}, {2, 6}, false, 3, 2, ccsd_t),
        // More holes than particles, and one spin with holes alone or particles alone.
        phases_of_a_run<Real64>(9, {7, 2}, {6, 3}, false, 1, 8, ccsd_t),
        phases_of_a_run<Real64>(9, {8, 1}, {2, 7}, false, 1, 0, ccsd_t),
        phases_of_a_run<Real64>(9, {8, 1}, {0, 9}, false, 1, 0, ccsd),
        phases_of_a_run<Real64>(9, {7, 2}, {7, 2}, true, 1, 0, ccsd_t),
        phases_of_a_run<Real64>(9, {9, 0}, {4, 5}, false, 2, 8, ccsd_t)};
    std::ranges::sort(seen);
    std::cout << "largest phases:";
    for (const std::string& name : seen) {
        std::cout << ' ' << name;
    }
    std::cout << '\n';
    check(seen.front() != seen.back(), "one phase is always the largest");
}

// The densities with the triples at their plan and one byte below. The weights belong to it.
template <RealScalar R>
void live_triples_densities(const ReferenceSpace<R>& space, const ContractionBackend<R>& backend,
                            const Amplitudes<R>& t, const Amplitudes<R>& lambda,
                            const ConnectedBlocks<R>& blocks, Index held, const std::string& what) {
    constexpr Index objects = 8192;
    const auto x = triples_derivative<R>(space, backend, t, WeightStorage::full, Index{1} << 40, 0,
                                         R(pass_limit_factor));
    const Index weights = x.weights.bytes();
    check(weights > 0, what + ": weights");
    const Index plan =
        held + weights +
        cc::detail::element_bytes<R>() *
            cc::detail::plan_densities({backend.basis_size(), space.spin(alpha).counts(),
                                        space.spin(beta).counts(), space.closed_shell},
                                       true);
    const std::size_t before = requested;
    most_requested = requested;
    correlated_densities(space, backend, t, lambda, blocks, &x, plan, held);
    const Index asked = static_cast<Index>(most_requested - before);
    const Index caller = held + weights + cc::detail::held_bytes(space) +
                         2 * cc::detail::held_bytes(t) + blocks.bytes();
    check(asked <= plan - caller + objects, what + ": densities with triples requested " +
                                                std::to_string(asked) + " bytes, planned " +
                                                std::to_string(plan - caller));
    small_refusal(what + ", densities with triples", [&] {
        fails([&] { correlated_densities(space, backend, t, lambda, blocks, &x, plan - 1, held); },
              ErrorKind::invalid_input, std::to_string(plan));
    });
}

// Both phases at their plan and one byte below, with what operator new was asked for.
template <RealScalar R> void live_gradient(Index n, OrbitalCounts a, OrbitalCounts b, bool closed) {
    const std::string what = "gradient " + std::to_string(a.occupied) + ' ' +
                             std::to_string(b.occupied) + (closed ? " closed" : "");
    auto space = empty_space<R>(n, a, closed ? OrbitalCounts{0, 0} : b);
    if (closed) {
        space.spins[1] = {};
        space.closed_shell = true;
    }
    Integers<R> draw(5);
    for (auto& c : space.spins) {
        const auto [o, v] = c.counts();
        c.energies = linalg::Vector<R>(o + v);
        for (Index p = 0; p < o + v; ++p) {
            c.energies(p) = R(p < o ? -1 : 1);
            (p < o ? c.occupied(p, p) : c.virtuals(p, p - o)) = R(1);
        }
    }
    linalg::Matrix<R> h(n, n);
    for (Index p = 0; p < n; ++p) {
        h(p, p) = R(p < a.occupied ? -1 : 1);
    }
    std::vector<R> eri(static_cast<std::size_t>(n * n * n * n));
    for (Index p = 0; p < n; ++p) { // only (pp|pp), so that nothing couples
        eri[static_cast<std::size_t>(p * (1 + n + n * n + n * n * n))] = R(1) / R(64);
    }
    const AoBackend<R> backend(h.view(), eri);
    const Amplitudes<R> t = closed ? random_closed<R>(a, 7, 5) : random_amplitudes<R>(a, b, 7, 5);
    constexpr Index objects = 8192; // vectors of a few arrays and the rows of the history
    MultiplierOptions<R> o;
    o.residual = scalar_traits<R>::largest(); // one evaluation holds everything
    const Index held = 1000;
    Index plan = 0;
    Amplitudes<R> lambda = closed ? Amplitudes<R>(a) : Amplitudes<R>(a, b);
    {
        const std::size_t before = requested;
        most_requested = requested;
        auto r = solve_multipliers(space, backend, t, &t, o, held);
        const Index asked = static_cast<Index>(most_requested - before);
        const Index caller = held + cc::detail::held_bytes(space) + 2 * cc::detail::held_bytes(t);
        plan = r.planned_bytes;
        expect(plan,
               held + cc::detail::element_bytes<R>() *
                          cc::detail::plan_multipliers({n, a, b, closed}, 8, true),
               what + ": plan");
        check(r.peak_bytes <= plan, what + ": beyond the plan");
        check(asked >= r.peak_bytes - caller && asked <= r.peak_bytes - caller + objects,
              what + ": requested " + std::to_string(asked) + " bytes, counted " +
                  std::to_string(r.peak_bytes - caller));
        o.memory_limit = plan;
        solve_multipliers(space, backend, t, &t, o, held);
        lambda = std::move(r.lambda);
    }
    o.memory_limit = plan - 1;
    small_refusal(what, [&] {
        fails([&] { solve_multipliers(space, backend, t, &t, o, held); }, ErrorKind::invalid_input,
              std::to_string(plan));
    });
    const auto blocks = connected_blocks(space, t, lambda);
    const Index most = held + cc::detail::element_bytes<R>() *
                                  cc::detail::plan_densities({n, a, b, closed}, false);
    const std::size_t before = requested;
    most_requested = requested;
    const auto d = correlated_densities(space, backend, t, lambda, blocks, nullptr, most, held);
    const Index asked = static_cast<Index>(most_requested - before);
    const Index caller =
        held + cc::detail::held_bytes(space) + 2 * cc::detail::held_bytes(t) + blocks.bytes();
    check(asked <= most - caller + objects, what + ": densities requested " +
                                                std::to_string(asked) + " bytes, planned " +
                                                std::to_string(most - caller));
    small_refusal(what + ", densities", [&] {
        fails(
            [&] {
                correlated_densities(space, backend, t, lambda, blocks, nullptr, most - 1, held);
            },
            ErrorKind::invalid_input, std::to_string(most));
    });
    live_triples_densities(space, backend, t, lambda, blocks, held, what);
}

// The largest slice with its workspace in the requests for a free AO row.
template <RealScalar R> class FreeRows final : public Forwarding<R> {
  public:
    using Forwarding<R>::Forwarding;
    mutable Index most = 0;

  private:
    void add_free_row(const FreeRowRequest<R>& request, linalg::MatrixView<R> result,
                      std::span<R> work) const override {
        const FreeRowShape shape = request.shape();
        Index slice = 1;
        for (std::size_t k = 0; k < shape.columns.size(); ++k) {
            slice *= k == shape.outer ? 1 : shape.columns[k].columns;
        }
        most = std::max(most, slice + static_cast<Index>(work.size()));
        Forwarding<R>::add_free_row(request, result, work);
    }
};

// More holes than particles: the slices with three or two holes are the largest. The whole
// phase at its plan, and the slices against their term of the plan, without the matrices
// whose allowance would hide a missing one.
void more_holes(Index n, OrbitalCounts a, OrbitalCounts b, bool closed) {
    using R = Real64;
    const std::string what = "more holes, " + std::to_string(n);
    const linalg::Matrix<R> h(n, n);
    std::vector<R> eri(static_cast<std::size_t>(n * n * n * n));
    const AoBackend<R> inner(h.view(), eri);
    const FreeRows<R> backend(inner);
    auto space = empty_space<R>(n, a, closed ? OrbitalCounts{0, 0} : b);
    if (closed) {
        space.spins[1] = {};
        space.closed_shell = true;
    }
    for (auto& c : space.spins) {
        c.energies = linalg::Vector<R>(c.fock.rows());
    }
    const Amplitudes<R> t = closed ? random_closed<R>(a, 7, 5) : random_amplitudes<R>(a, b, 7, 5);
    const auto blocks = connected_blocks(space, t, t);
    // Zeros in the shapes of the triples.
    TriplesDerivative<R> triples{.source = closed ? Amplitudes<R>(OrbitalCounts{0, 0})
                                                  : Amplitudes<R>({0, 0}, {0, 0})};
    triples.weights = TriplesWeights<R>(WeightStorage::averaged, closed, a, closed ? a : b);
    for (std::size_t s = 0; s < (closed ? 1U : 2U); ++s) {
        const auto [o, v] = s == 0 ? a : b;
        triples.density.emplace_back(o + v, o + v);
    }
    const Index plan =
        8 * cc::detail::plan_densities({n, a, b, closed}, true) + triples.weights.bytes();
    correlated_densities(space, backend, t, t, blocks, &triples, plan, 0);

    const OrbitalCounts d = closed ? a : b;
    const Index o = std::max(a.occupied, d.occupied), v = std::max(a.virtuals, d.virtuals),
                q = std::max({a.occupied * a.virtuals, d.occupied * d.virtuals,
                              a.occupied * d.virtuals, d.occupied * a.virtuals}),
                cube = 2 * n * n * n;
    const Index slice =
        std::max({q * v, q * o, o * o * o, cc::detail::triples_theta_slice(closed, a, d)});
    check(backend.most <= cube + slice, what + ": a slice beyond its term");
    check(backend.most > cube + q * v, what + ": the slices of the holes are not needed");
    // This term decides in the first case; in the second those of the rings do.
    const Index step = std::max({cube + slice, 2 * 32 * n * n, 3 * q * q});
    const Index x = a.occupied * a.virtuals, y = b.occupied * b.virtuals;
    const Index aa = a.occupied * a.occupied, bb = b.occupied * b.occupied;
    const Index held = closed ? 20 * n * n + 2 * (x + x * x) + 3 * x * x + aa * aa
                              : 40 * n * n + 2 * (x + y) + 3 * (x * x + y * y + x * y) +
                                    (x + y) * (x + y) + aa * b.virtuals * b.virtuals +
                                    bb * a.virtuals * a.virtuals + aa * aa + bb * bb + aa * bb;
    expect(cc::detail::plan_densities({n, a, b, closed}, true), held + step, what + ": plan");
    std::cout << what << ": " << backend.most << " of " << cube + slice << " elements\n";
}

// Without an excitation: no block, no array of rank four and no limit. Blocks of the usual
// shapes would have at least n^4 elements.
void gradient_without_excitation(OrbitalCounts a, OrbitalCounts b, bool closed) {
    using R = Real64;
    const Index n = 24;
    const linalg::Matrix<R> h(n, n);
    const std::vector<R> eri(static_cast<std::size_t>(n * n * n * n));
    const AoBackend<R> backend(h.view(), eri);
    auto space = empty_space<R>(n, a, closed ? OrbitalCounts{0, 0} : b);
    if (closed) {
        space.spins[1] = {};
        space.closed_shell = true;
    }
    const Amplitudes<R> t = closed ? Amplitudes<R>(a) : Amplitudes<R>(a, b);
    constexpr Index objects = 4096;
    const std::size_t before = requested;
    most_requested = requested;
    const auto blocks = connected_blocks(space, t, t);
    check(blocks.bytes() == 0 && blocks.closed_shell == closed, "no excitation: held bytes");
    check(static_cast<Index>(most_requested - before) <= objects, "no excitation: blocks");
    const auto d = correlated_densities(space, backend, t, t, blocks, nullptr, 0, 0);
    // D(0) and Theta of each set, n by n.
    check(static_cast<Index>(most_requested - before) <= (closed ? 2 : 4) * 8 * n * n + objects,
          "no excitation: densities");
    check(d.spin_summed == closed && d.theta.size() == (closed ? 1U : 2U), "no excitation: form");
}

// The limit accepts or refuses and changes no number.
void gradient_limits() {
    using R = Real64;
    const Chain<R> c(7, 3, 2, false);
    MultiplierOptions<R> o;
    const auto t = solve(c.space, c.backend).amplitudes;
    const auto a = solve_multipliers(c.space, c.backend, t, nullptr, o, 0);
    o.memory_limit = a.planned_bytes;
    const auto b = solve_multipliers(c.space, c.backend, t, nullptr, o, 0);
    check(a.history.size() > 3 && b.peak_bytes == a.peak_bytes, "gradient limits: peak");
    identical(a.lambda, b.lambda, "gradient limits: multipliers");
    const auto blocks = connected_blocks(c.space, t, a.lambda);
    const Index least = 8 * cc::detail::plan_densities({7, {3, 4}, {2, 5}, false}, false);
    const auto with = [&](Index limit) {
        return correlated_densities(c.space, c.backend, t, a.lambda, blocks, nullptr, limit, 0);
    };
    const auto d = with(least), e = with(Index{1} << 30);
    for (std::size_t s = 0; s < 2; ++s) {
        check(equal<R>(d.correction[s].view(), e.correction[s].view()) &&
                  equal<R>(d.theta[s].view(), e.theta[s].view()),
              "gradient limits: densities");
    }
}

template <RealScalar R> void live_gradients(Index n) {
    live_gradient<R>(n, {3, n - 3}, {}, true);
    live_gradient<R>(n, {n - 3, 3}, {}, true); // more holes than particles
    live_gradient<R>(n, {3, n - 3}, {2, n - 2}, false);
    live_gradient<R>(n, {n - 2, 2}, {2, n - 2}, false);
    live_gradient<R>(n, {3, n - 3}, {0, n}, false);
}

void gradient() {
    gradient_plans();
    whole_plans();
    whole_runs();
    gradient_limits();
    gradient_without_excitation({24, 0}, {}, true);
    gradient_without_excitation({24, 0}, {24, 0}, false);
    gradient_without_excitation({24, 0}, {0, 24}, false);
    more_holes(34, {31, 3}, {}, true);
    more_holes(16, {15, 1}, {11, 5}, false);
    live_gradients<Binary64>(12);
    live_gradients<Binary32>(9);
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        if (argc > 1) {
            check(argv[1] == std::string("gradient"), "usage: test_cc_memory [gradient]");
            gradient();
            return 0;
        }
        plans();
        triples_plans();
        overflow();
        counter();
        operators();
        fock_phase<Binary64>();
        live<Binary64>(12, {1, 11}, {1, 11}, "transformation");
        live<Binary64>(12, {9, 3}, {8, 4}, "ladder");
        live<Binary32>(20, {10, 10}, {10, 10}, "ring");
        live<Binary64>(12, {1, 11}, {4, 8}, "ring"); // q belongs to unlike spins
        live<Binary64>(12, {6, 6}, {0, 12}, "ring");
        closed_shell<Binary64>(12, 1, "transformation");
        closed_shell<Binary64>(12, 9, "ladder");
        closed_shell<Binary32>(24, 12, "ring");
        live_triples<Binary64>(12, {4, 8}, {4, 8}, true, "triples, closed shell");
        live_triples<Binary32>(12, {3, 9}, {2, 10}, false, "triples, spin blocks");
        live_triples<Binary64>(12, {2, 10}, {1, 11}, false, "triples, one mixed block");
        live_triples<Binary64>(12, {2, 4}, {3, 9}, false, "triples, equal beta");
        live_triples<Binary64>(12, {4, 8}, {0, 12}, false, "triples, no beta electron");
        run_with_triples();
        triples_need_more(true);
        triples_need_more(false);
#if defined(MAHOQC_ENABLE_MPFR)
        live_triples<MultiPrecision>(8, {3, 5}, {2, 6}, false, "triples, mpfr");
        live<MultiPrecision>(12, {3, 9}, {0, 12}, "ring");
#endif
        std::cout << "refusals: at most " << largest_refusal << " of " << refusal_bytes
                  << " bytes\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

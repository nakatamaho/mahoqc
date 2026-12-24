// The memory plan, the counter, and what an evaluation really holds. This program
// replaces operator new and delete. See docs/design/cc.md, "Memory".
#include "../src/evaluate.hpp"
#include "problem.hpp"

#include "mahoqc/cc/ao_backend.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <new>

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
    cc::detail::plan_spin_blocks;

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
        ::operator delete(::operator new(std::numeric_limits<std::size_t>::max() - 8));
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
template <RealScalar R> class FockPhase final : public ContractionBackend<R> {
  public:
    using View = linalg::ConstMatrixView<R>;
    using Shapes = typename ContractionBackend<R>::Shapes;
    FockPhase(const ContractionBackend<R>& inner, const Counter& counter)
        : ContractionBackend<R>(inner.basis_size()), inner_(inner), counter_(counter) {}
    mutable Index live = -1;
    mutable std::size_t bytes = 0;

  private:
    Index fock_elements() const override { return inner_.fock_workspace(); }
    void form_fock(View a, View b, linalg::MatrixView<R> fa, linalg::MatrixView<R> fb,
                   std::span<R> work) const override {
        live = counter_.live();
        bytes = requested;
        inner_.fock(a, b, fa, fb, work);
    }
    Index block_elements(const Shapes& k) const override { return inner_.block_workspace(k); }
    void form_block(Spin s, Spin u, const std::array<Coefficient<R>, 4>& k, std::span<R> result,
                    std::span<R> work) const override {
        inner_.block(s, u, k[0], k[1], k[2], k[3], result, work);
    }
    Index ladder_elements(const LadderShape& s) const override {
        return inner_.pair_ladder_workspace(s);
    }
    void stream_ladder(const LadderRequest<R>& request,
                       const std::function<void(const PairProjection<R>&)>& consumer,
                       std::span<R> work) const override {
        inner_.pair_ladder(request, consumer, work);
    }
    Index slice_elements(Index, Index, Index) const override { return 0; }
    void form_slice(Spin, Spin, View, View, View, View, std::span<R>, std::span<R>) const override {
        throw std::runtime_error("the residual asked for a slice");
    }
    const ContractionBackend<R>& inner_;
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
} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        plans();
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
#if defined(MAHOQC_ENABLE_MPFR)
        live<MultiPrecision>(12, {3, 9}, {0, 12}, "ring");
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

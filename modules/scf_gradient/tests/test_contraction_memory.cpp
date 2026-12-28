// The planned bytes of the contraction phase against the bytes that are held on the heap. This
// program replaces operator new and delete. docs/design/mp2-gradients.md, "Memory of the
// contraction phase".
//
// The callbacks of the loop divide its time into intervals without a gap: from the last block of
// the one-electron integrals to the first shell, each call of `begin` and of `fill`, each time
// between two callbacks and that from the last one to the end of the contraction. The constructor
// of the stream is one more. In each the largest
// number of bytes is compared with the arrays that the design allows at that place and the
// matrices that it names beside them, so that one more array is seen wherever it is made.
#include "counting_allocator.hpp"

#include "contraction.hpp"
#include "pair_density_model.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/io/input.hpp"

#include <iostream>
#include <stdexcept>
#include <utility>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using namespace mahoqc::posthf::test;
using linalg::Matrix;
namespace grad = mahoqc::scf_gradient;

void check(bool ok, const std::string& what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <RealScalar R> system::Molecule<R> molecule() {
    io::SystemInput<R> input;
    for (const int x : {0, 2}) {
        io::Atom<R> atom;
        atom.element = "H";
        atom.position = {R(x), R(0), R(0)};
        input.geometry.atoms.push_back(atom);
    }
    return system::make_molecule(input);
}

// Derivative blocks of zeros: this test looks at the memory of the weights only.
template <RealScalar R> grad::detail::BlockSource<R> zeros(const std::vector<Index>& sizes) {
    grad::detail::BlockSource<R> out;
    out.sizes = sizes;
    for (std::size_t i = 0; i < sizes.size(); ++i)
        out.nuclei.push_back(static_cast<Index>(i % 2));
    const auto block = [sizes](Index slots, std::initializer_list<Index> shells) {
        Index size = 3 * slots;
        for (const Index s : shells)
            size *= sizes[static_cast<std::size_t>(s)];
        return std::vector<R>(static_cast<std::size_t>(size));
    };
    out.one_electron = [block](Index i, Index j) {
        return integrals::OneElectronDerivativeBlock<R>{block(2, {i, j}), block(2, {i, j}),
                                                        block(2, {i, j})};
    };
    out.attraction_center = [block](Index i, Index j, Index) { return block(1, {i, j}); };
    out.repulsion = [block](Index i, Index j, Index k, Index l) { return block(4, {i, j, k, l}); };
    return out;
}

// The bytes above `base` in one interval after the other.
class Watch {
  public:
    explicit Watch(Index slack) : slack_(slack) {}
    // The next intervals count from `base`; the present one goes on.
    void from(std::size_t base) { base_ = base; }
    // The end of an interval in which `allowed` bytes may be held.
    void end(Index allowed, const char* where) {
        const Index held = static_cast<Index>(most) - static_cast<Index>(base_);
        excess_ = std::max(excess_, held - allowed);
        reached_ = std::max(reached_, held);
        if (held > allowed + slack_ && !failure_)
            failure_ = where, held_ = held, allowed_ = allowed;
        most = live;
    }
    // What is held now: exactly the arrays, not less.
    void now(Index arrays, const char* where) {
        if (static_cast<Index>(live) - static_cast<Index>(base_) < arrays && !failure_)
            failure_ = where, held_ = -1, allowed_ = arrays;
    }
    void report(const std::string& what) const {
        check(failure_ == nullptr, what + ", " + (failure_ ? failure_ : "") + ": " +
                                       std::to_string(held_) + " bytes held, allowed " +
                                       std::to_string(allowed_));
    }
    Index excess() const { return excess_; }
    // The most of the intervals since it was asked for the last time.
    Index reached() { return std::exchange(reached_, 0); }

  private:
    Index slack_, excess_ = 0, reached_ = 0, held_ = 0, allowed_ = 0;
    std::size_t base_ = 0;
    const char* failure_ = nullptr; // no text is made while the bytes are counted
};

// `first`: numbers that the types keep once made are made here; nothing is compared.
template <RealScalar R> void measure(const Shape& shape, bool first = false) {
    const Index k = shape.functions, slot = stored_bytes<R>();
    const auto shells = ranges(shape.shells);
    const SpinReference<R> ref = reference<R>(shape);
    const auto hydrogen = molecule<R>();
    const auto source = zeros<R>(shape.shells);
    // Matrices of the determinant and of the weights, all zero.
    const Matrix<R> square(k, k);
    const grad::detail::SpinDensities<R> densities{Matrix<R>(k, k), Matrix<R>(k, k)};
    const scf::SpinFock<R> fock{Matrix<R>(k, k), Matrix<R>(k, k), R(0), R(0)};
    scf::Orthogonalization<R> reduction;
    reduction.retained = Matrix<R>(k, k);
    reduction.spectrum = linalg::Vector<R>(k);
    const auto kind = basis::FunctionKind::cartesian;
    const grad::detail::Determinant<R> determinant{hydrogen, square, densities, fock, reduction,
                                                   kind,     R(0),   nullptr,   false};
    const auto start = grad::detail::overlap_gap<R>(reduction, kind);
    // Beside the counted numbers: the products of MPFR numbers; 64 bytes for the lists of counts.
    const Index slack = 64 + (scalar_traits<R>::name == "mpfr" ? 32 * slot : 0);
    // A new interval begins with each block of the one-electron integrals.
    auto watched = source;
    watched.attraction_center = [&](Index i, Index j, Index c) {
        auto out = source.attraction_center(i, j, c);
        most = live;
        return out;
    };
    // The most that the loop of the reference alone holds from the last of them to its first
    // quartet.
    std::size_t reference_alone = 0;
    {
        const std::size_t before = live;
        watched.repulsion = [&](Index i, Index j, Index l, Index o) {
            if (i == 0)
                reference_alone = most - before;
            return source.repulsion(i, j, l, o);
        };
        (void)grad::detail::contract<R>(determinant, watched, start, nullptr);
    }
    for (const KeptAmplitudes over : {KeptAmplitudes::active, KeptAmplitudes::occupied}) {
        const std::string what = std::string(scalar_traits<R>::name) + ", " + shape.name +
                                 (over == KeptAmplitudes::occupied ? ", padded" : "");
        const std::size_t before = live;
        const PairDensityPlan plan = plan_pair_density(ref, over, shells);
        // The numbers of the plan, for the arrays that exist in each interval.
        Index pairs_of_all = 0, one_index = 0, largest_slice = 0, holes = 0, particles = 0;
        const Index sets = std::ssize(shape.spins);
        for (const SpinCounts& t : shape.spins) {
            const Index x = t.active * t.virtuals;
            pairs_of_all += x;
            holes += k * t.active;
            if (x > 0)
                particles = std::max(particles, t.virtuals);
            for (const SpinCounts& s : shape.spins) {
                const bool same = sets == 2 && &s == &t;
                if (x == 0 || s.active * s.virtuals == 0 ||
                    (same && (s.active < 2 || s.virtuals < 2)))
                    continue;
                one_index = std::max(one_index, std::max(s.active, s.virtuals) * x);
                largest_slice = std::max(largest_slice, s.active * s.virtuals);
            }
        }
        Watch watch(slack);
        Index kept = 0, highest = 0; // the latter without matrices and derivative blocks
        bool streamed = false;
        {
            const Mp2Densities<R> t = amplitudes(ref, over);
            for (const auto& block : t.amplitudes)
                kept += block.values.size() * slot;
            std::size_t base = live;
            const Index blocks = static_cast<Index>(base - before);
            // The object holds the active columns and lists for each shell and each spin.
            watch.from(base);
            most = live;
            PairDensity<R> pairs(ref, t, shells, plan.peak_bytes);
            const Index lists =
                std::ssize(shells) * static_cast<Index>(sizeof(ShellRange)) + 1024 * sets;
            watch.end(holes * slot + lists, "the object of the stream");

            Index size = 0, upto = 0, widest = 0, block = 0;
            const auto first_array = [&]() -> Index { return size * upto * pairs_of_all * slot; };
            const auto buffer = [&]() -> Index { return size * widest * upto * upto * slot; };
            bool inside = false; // of the loop over the quartets
            const auto enter = [&] {
                // Before the loop no array exists: D of both spins and the four terms of 3 x 2.
                watch.from(base + reference_alone);
                watch.end((k * k + 4 * 6) * slot, "before the first shell");
                watch.from(base = live);
                inside = true;
            };
            auto counted = watched;
            const grad::PairStream<R> stream{
                shape.shells,
                [&](Index m) {
                    if (m == 0)
                        enter();
                    else
                        watch.end(first_array() + buffer() + block, "the quartets");
                    const std::size_t s = static_cast<std::size_t>(m);
                    const Index before_it = first_array(); // released first
                    block = 0, size = shells[s].size, upto = shells[s].first + size;
                    widest = std::max(widest, size);
                    (void)watch.reached();
                    pairs.begin(m);
                    watch.now(first_array(), "after begin");
                    watch.end(std::max(before_it,
                                       first_array() + (size * one_index + largest_slice) * slot),
                              "begin");
                    highest = std::max(highest, watch.reached());
                },
                [&](Index n, std::span<R> to) {
                    watch.end(first_array() + buffer() + block, "before fill");
                    watch.now(first_array() + buffer(), "before fill");
                    highest = std::max(highest, static_cast<Index>(live - base));
                    pairs.fill(n, to);
                    watch.end(first_array() + buffer() + upto * (upto + particles) * slot, "fill");
                    block = 0;
                }};
            counted.repulsion = [&](Index i, Index j, Index l, Index o) {
                if (!inside)
                    enter();
                else
                    watch.end(first_array() + buffer() + block, "the quartets");
                auto out = source.repulsion(i, j, l, o);
                block = std::ssize(out) * slot;
                most = live;
                return out;
            };
            streamed = !pairs.empty();
            const grad::CorrelationWeights<R> weights{square,
                                                      square,
                                                      square,
                                                      std::nullopt,
                                                      &reduction,
                                                      R(0),
                                                      streamed ? &stream : nullptr};
            base = live;
            const auto got = grad::detail::contract<R>(determinant, counted, start, &weights);
            // The last quartet, then the matrices of the result with 3 x 2 elements.
            watch.end(first_array() + buffer() + block + 6 * 6 * slot, "after the last quartet");
            check(got.total.columns() == 2, what + ": no result");
            // Besides them the numbers of the struct, whose digits are on the heap for MPFR: the
            // measured values and the six sums for the checks of the density matrices.
            check(blocks >= kept && blocks <= kept + 512 * sets + 6 * slot,
                  what + ": bytes of the amplitudes");
        }
        const bool released = live == before; // before a text of the test is made
        if (first)
            continue;
        watch.report(what);
        check(released, what + ": something is not released");
        check(kept == plan.amplitude_bytes, what + ": amplitudes");
        const Index arrays = plan.peak_bytes - plan.amplitude_bytes;
        std::cout << what << ": plan " << plan.peak_bytes << " amplitudes " << kept << " arrays "
                  << highest << ", at most " << watch.excess() << " bytes beside what is named\n";
        const Index beside = slack + largest_slice * slot; // the slice of begin
        check(highest >= arrays && highest <= arrays + (arrays > 0 ? beside : 0) &&
                  streamed == (arrays > 0),
              what + ": other arrays than planned: " + std::to_string(arrays));
    }
}

template <RealScalar R> void run() {
    measure<R>(shapes().front(), true);
    for (const Shape& shape : shapes())
        measure<R>(shape);
    // Shells of one function: the arrays of the shell before, if they were still held, would be
    // more than the scratch that the plan counts beside the new ones.
    measure<R>({"twelve shells", 12, {{6, 6, 6}}, std::vector<Index>(12, 1)});
}
} // namespace

int main() {
    try {
        establish_numerical_context();
        run<Binary32>();
        run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        mp_set_memory_functions(take, resize, release);
        run<MultiPrecision>();
#endif
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

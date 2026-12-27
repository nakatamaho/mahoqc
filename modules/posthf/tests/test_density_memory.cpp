// The planned bytes of the densities phase against the bytes that are held on the heap. This
// program replaces operator new and delete. docs/design/mp2-gradients.md, "Memory plan".
#include "counting_allocator.hpp"
#include "densities.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/stored_bytes.hpp"

#include <iostream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using enum KeptAmplitudes;
using linalg::Matrix;

struct Set {
    Index occupied;
    std::vector<Index> frozen;
};
struct Shape {
    const char* name;
    scf::Method method;
    Index k, n;
    std::vector<Set> spins;
};

// Numbers without a meaning, with gaps.
template <RealScalar R> SpinReference<R> reference(const Shape& shape) {
    SpinReference<R> ref;
    ref.method = shape.method;
    ref.spin_summed = shape.method == scf::Method::rhf;
    int seed = 7;
    const auto draw = [&seed]() -> R {
        seed = seed * 75 % 65537;
        return R(seed % 201 - 100) / R(256);
    };
    for (const Set& given : shape.spins) {
        SpinOrbitals<R> s;
        s.occupied = given.occupied;
        s.frozen = given.frozen;
        s.coefficients = Matrix<R>(shape.k, shape.n);
        s.fock = Matrix<R>(shape.n, shape.n);
        s.energies = linalg::Vector<R>(shape.n);
        for (Index p = 0; p < shape.n; ++p) {
            s.energies(p) = R(int(p)) + R(p < s.occupied ? -20 : 1);
            for (Index mu = 0; mu < shape.k; ++mu)
                s.coefficients(mu, p) = draw();
            for (Index q = 0; q < shape.n; ++q)
                s.fock(q, p) = draw();
        }
        for (Index i = 0; i < s.occupied; ++i)
            if (!std::ranges::binary_search(s.frozen, i))
                s.active.push_back(i);
        ref.spins.push_back(std::move(s));
    }
    return ref;
}

template <RealScalar R> void measure(const Shape& shape) {
    const Index k = shape.k, slot = stored_bytes<R>();
    const SpinReference<R> ref = reference<R>(shape);
    std::vector<R> eri(static_cast<std::size_t>(k * k * k * k));
    for (std::size_t i = 0; i < eri.size(); ++i)
        eri[i] = R(static_cast<int>(i * 37 % 101) - 50) / R(128);
    const Matrix<R> none_needed;
    const scf::ScfProblem<R> problem{none_needed,  none_needed, none_needed, eri,
                                     {k, k, k, k}, 0,           0,           R(0)};
    // The matrices that live as long as the arrays: the active holes, a sum with its correction
    // and one increment for D(0) and Theta of each spin, two forms of t over (i, a), singles.
    Index matrices = 0;
    for (const auto& s : ref.spins) {
        const Index o = std::ssize(s.active), v = shape.n - s.occupied;
        matrices += k * o + 3 * (o * o + v * v + k * (o + v)) + o * v;
        if (shape.method == scf::Method::rohf)
            matrices += o * v;
    }
    for (const KeptAmplitudes kept : {none, active, occupied}) {
        const Mp2DensityPlan plan = plan_mp2_densities(ref, kept);
        const std::size_t before = live;
        most = live;
        {
            const auto x = posthf::detail::densities<R>(ref, problem, kept, plan.peak_bytes);
            Index returned = 0;
            for (const auto& block : x.amplitudes)
                returned += block.values.size() * slot;
            if (returned != plan.amplitude_bytes)
                throw std::runtime_error(std::string(shape.name) + ": returned amplitudes");
        }
        const Index held = static_cast<Index>(most - before),
                    wanted = plan.peak_bytes + matrices * slot;
        std::cout << scalar_traits<R>::name << ' ' << shape.name << ' ' << int(kept) << ": plan "
                  << plan.peak_bytes << " matrices " << matrices * slot << " held " << held << '\n';
        if (live != before)
            throw std::runtime_error(std::string(shape.name) + ": something is not released");
        // Beyond the numbers: objects, lists of columns, names, and scratch of MPFR products.
        const Index slack = 2048 + 32 * slot;
        if (plan.peak_bytes > plan.amplitude_bytes && (held < wanted || held > wanted + slack))
            throw std::runtime_error(std::string(shape.name) + ": other bytes than planned");
        // Nothing of rank three or four is reserved for a refusal.
        if (plan.peak_bytes == 0)
            continue;
        most = live;
        const std::size_t start = live;
        try {
            static_cast<void>(
                posthf::detail::densities<R>(ref, problem, kept, plan.peak_bytes - 1));
        } catch (const Error& e) {
            if (e.location() != "mp2.memory_mib" || most - start > 2048)
                throw std::runtime_error(std::string(shape.name) + ": refusal");
            continue;
        }
        throw std::runtime_error(std::string(shape.name) + ": a limit one byte too small");
    }
}

template <RealScalar R> void run() {
    using enum scf::Method;
    for (const Shape& shape : {
             Shape{"closed", rhf, 9, 9, {{4, {}}}},
             Shape{"closed with a core", rhf, 9, 8, {{4, {1}}}},
             Shape{"unequal", uhf, 9, 9, {{5, {}}, {2, {}}}},
             Shape{"unequal cores", rohf, 9, 9, {{5, {0, 3}}, {3, {1}}}},
             Shape{"more beta particles", uhf, 8, 8, {{6, {}}, {1, {}}}},
             // The arrays of step 3 are more than K^3 only with many particles of one spin and
             // many pairs of the other.
             Shape{"step 3 largest", uhf, 16, 16, {{8, {}}, {1, {}}}},
             Shape{"beta frozen", rohf, 9, 8, {{4, {}}, {2, {0, 1}}}},
             Shape{"no beta", uhf, 9, 9, {{3, {0}}, {0, {}}}},
             Shape{"no alpha virtual", uhf, 7, 7, {{7, {}}, {2, {0}}}},
             Shape{"all frozen", uhf, 7, 7, {{2, {0, 1}}, {1, {0}}}},
         })
        measure<R>(shape);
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

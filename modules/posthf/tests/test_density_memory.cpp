// The planned bytes of the densities phase and of order two against the bytes that are held on the
// heap. This program replaces operator new and delete. docs/design/mp2-gradients.md, "Memory plan"
// and "Memory of order two".
#include "counting_allocator.hpp"
#include "densities.hpp"
#include "density_matrices.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/stored_bytes.hpp"

#include <iostream>
#include <limits>
#include <optional>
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

// Order two, one interval after the other without a gap: the turn, the filling, the release of the
// amplitudes, the checks, the update and the checks again. In each the largest number of bytes is
// that of the arrays of the design and of the matrices that are named here.
template <RealScalar R> void order_two(const Shape& shape) {
    const Index k = shape.k, n = shape.n, slot = stored_bytes<R>();
    SpinReference<R> ref = reference<R>(shape);
    if (shape.method == scf::Method::rohf) {
        ref.common.coefficients = ref.spins[0].coefficients.clone();
        for (auto& s : ref.spins) {
            s.rotation = Matrix<R>(n, n);
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p)
                    if ((p < s.occupied) == (q < s.occupied))
                        s.rotation(p, q) = R(static_cast<int>(p * 5 + q * 3) % 7 - 3) / R(8);
        }
    }
    std::vector<R> eri(static_cast<std::size_t>(k * k * k * k), R(R(1) / R(64)));
    const Matrix<R> s(k, k);
    const scf::ScfProblem<R> problem{s, s, s, eri, {k, k, k, k}, 0, 0, R(0)};
    scf::Orthogonalization<R> reduction;
    reduction.spectrum = linalg::Vector<R>(k);
    for (Index i = 0; i < k; ++i)
        reduction.spectrum(i) = R(1);
    reduction.x = Matrix<R>(k, n);
    const Mp2DensityMatrices<R> matrices(ref, problem, reduction);
    std::vector<Matrix<R>> d;
    for (std::size_t i = 0; i < ref.spins.size(); ++i)
        d.emplace_back(n, n);
    const auto frame = matrices.rotate_density(d);
    const Mp2OrderTwoPlan plan = plan_mp2_order_two(ref);
    const Index checks = (k * k * k + n * k * k) * slot;
    // Beyond the numbers: names and lists of columns, a fiber, scratch of MPFR.
    const Index slack = 2048 + 32 * slot + n * slot;
    const auto within = [&](const char* step, std::size_t before, Index least, Index extra) {
        const Index held = static_cast<Index>(most - before);
        std::cout << "  " << step << ": arrays " << least << " held " << held << '\n';
        if (held < least || held > least + extra + slack)
            throw std::runtime_error(std::string(shape.name) + ": order two, " + step);
    };
    const auto start = [] {
        most = live;
        return live;
    };
    std::cout << scalar_traits<R>::name << ' ' << shape.name << ": plan of order two "
              << plan.peak_bytes << '\n';
    const std::size_t empty = live;
    {
        auto t = posthf::detail::densities<R>(ref, problem, order_two_amplitudes(shape.method),
                                              std::numeric_limits<Index>::max());
        Index kept = 0;
        for (const auto& block : t.amplitudes)
            kept += block.values.size() * slot;
        if (kept != plan.amplitude_bytes)
            throw std::runtime_error(std::string(shape.name) + ": amplitudes of order two");
        std::size_t before = start();
        std::optional<Mp2FrameAmplitudes<R>> turned = matrices.rotate_amplitudes(t);
        within("turn", before, 0, 0);
        before = start();
        // The tables of the container: an integer for each index of an orbital, a label.
        rdm::DensityMatrix<R> density = matrices.density_two(frame, *turned);
        within("fill", before, plan.density_bytes, 32 * n);
        before = live;
        turned.reset();
        if (static_cast<Index>(before - live) < kept)
            throw std::runtime_error(std::string(shape.name) + ": the amplitudes are not released");
        const auto check = [&](const char* step) {
            const std::size_t begin = start();
            const auto values = matrices.check_two(Mp2Matrices::relaxed, density, frame, {}, {});
            // Two partial traces, each one matrix for each spin, and at another time than the
            // arrays the list of the pairs of an order.
            within(step, begin, checks, 2 * n * (n + 1) * slot + 1024);
        };
        check("checks");
        before = start();
        matrices.relax(density, frame, frame);
        within("update", before, 0, 0);
        check("checks again");
        if (plan.peak_bytes != plan.density_bytes + std::max(plan.amplitude_bytes, checks))
            throw std::runtime_error(std::string(shape.name) + ": the plan of order two");
    }
    if (live != empty)
        throw std::runtime_error(std::string(shape.name) + ": order two is not released");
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
         }) {
        measure<R>(shape);
        if (shape.k < 16) // the time of its checks with multiple precision
            order_two<R>(shape);
    }
    // The amplitudes are more than the arrays of the checks.
    order_two<R>(Shape{"many amplitudes", rohf, 12, 12, {{6, {0}}, {6, {}}}});
    order_two<R>(Shape{"no virtual orbital", rhf, 4, 4, {{4, {}}}});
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

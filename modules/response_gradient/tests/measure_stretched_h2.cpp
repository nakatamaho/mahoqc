// Prints the stress case of the orbital response recorded in docs/verification/mp2-gradients.md,
// "Part B, step 2: results": H2 in 6-31G with UHF at distances just above the one where its
// solution leaves that of RHF, where the lowest eigenvalue of A goes to zero. Not a test, and no
// constant of the program is fitted to it.
//
// Usage: measure_stretched_h2 DATA_DIRECTORY
//
// For each type one line about its own run and one against the next wider type:
//   S^2       of the determinant. No branch is named: next to the point where the solutions part a
//             small S^2 belongs to either.
//   lowest    eigenvalue of A; `scaled` that of M^-1/2 A M^-1/2, which the solver sees, and the
//             `estimated gate` of its two observations, from the whole spectrum and all steps; the
//             solver takes the Ritz values and the steps of one cycle
//   solver    largest difference of z from the solution by elimination of the same data with guard
//             digits: the error of the solver and of the Fock builds alone
//   apart     DIFFERENCES from the run of the next wider type, whose SCF ended in another point: of
//             z after the phases of the orbitals and the names of the spins were matched, of D over
//             functions, and of both energies. `overlap` is the smallest |c^T S c'| of matched
//             orbitals; far from one the numbers of z do not belong together.
#include "molecules.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <array>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;

std::size_t index(Index i) { return static_cast<std::size_t>(i); }

template <RealScalar R> std::string text(const R& x) {
    std::ostringstream out;
    out << std::scientific << std::setprecision(1) << math::convert<Binary64>(x);
    return out.str();
}

Recipe stretched(const std::string& distance, scf::Method method) {
    return {"h2", {{"H", {"0", "0", "0"}}, {"H", {"0", "0", distance}}}, {}, 0, 1, 1, method};
}

// A molecule with the solution that a guess leads to, and what the comparison needs.
template <RealScalar R> struct Point {
    std::string error;
    std::array<Matrix<R>, 2> relaxed, orbitals;
    std::array<std::vector<R>, 2> z;
    Matrix<R> overlap;
    R raw{}, corrected{}, residual{}, coupling{}, spin_squared{}, largest{}, solver{}, gate{};
    Real64 lowest = 0, scaled = 0;
    Index iterations = 0, steps = 0;
    bool negative = false, singular = false;
};
template <RealScalar R>
Point<R> point(const std::string& distance, const basis::DataLocation& library) {
    using G = Guard<R>;
    using T = Twofold<G>;
    Point<R> out;
    try {
        Molecule<R> m(stretched(distance, scf::Method::uhf), library, false, "6-31g");
        // The first two orbitals mixed with opposite signs in the two spins.
        const Index k = m.m.result.coefficients.rows();
        scf::ScfGuess<R> guess{Matrix<R>(k, 1), Matrix<R>(k, 1)};
        for (Index mu = 0; mu < k; ++mu) {
            const R g = R(4) * m.m.result.coefficients(mu, 0) / R(5),
                    u = R(3) * m.m.result.coefficients(mu, 1) / R(5);
            guess.occupied(mu, 0) = g + u;
            (*guess.beta)(mu, 0) = g - u;
        }
        scf::ScfOptions<R> options = m.m.options;
        options.max_iterations = 5000;
        m.m.options.max_iterations = 5000;
        m.m.result = scf::solve<R>(m.m.problem, options, guess);
        out.iterations = std::ssize(m.m.result.history);
        out.spin_squared = m.m.result.unrestricted->spin_squared;
        const Response<R> r(m, 0);
        out.lowest = convert<Binary64>(Spectrum<G>(r.dense).values(0));
        Dense<G> scaled = r.dense;
        std::vector<G> root;
        for (const ResponseSpin<R>& s : r.orbitals.spins)
            for (Index i = 0; i < s.occupied; ++i)
                for (Index a = s.occupied; a < s.energies.size(); ++a)
                    root.push_back(math::sqrt(
                        math::max(convert<G>(R(math::abs(R(s.energies(a) - s.energies(i))))),
                                  G(G(1) / G(10)))));
        for (Index q = 0; q < scaled.size; ++q)
            for (Index p = 0; p < scaled.size; ++p)
                scaled.matrix(p, q) = scaled.matrix(p, q) / T(root[index(p)]) / T(root[index(q)]);
        const Spectrum<G> seen(scaled);
        out.scaled = convert<Binary64>(seen.values(0));
        const auto energy = posthf::mp2<R>({m.m.problem, m.m.result, m.m.options}, {});
        const RelaxedDensities<R> x = r.run();
        out.gate = math::max(
            R(R(64) * scalar_traits<R>::epsilon() * math::from_integer<R>(x.response.iterations) *
              convert<R>(seen.values(scaled.size - 1))),
            x.response.resolution);
        out.raw = energy.total;
        out.corrected = out.raw + x.energy_correction;
        out.steps = x.response.iterations;
        out.residual = x.response.residual;
        out.largest = x.response.largest_multiplier;
        out.coupling = x.measured.coupling;
        out.negative = x.response.negative_curvature;
        out.singular = x.response.near_singular;
        const Vector<R> z = solution(r.orbitals, x);
        const Guarded<G> inverse = r.dense.inverse();
        for (Index p = 0; p < z.size(); ++p) {
            T want(0);
            for (Index q = 0; q < z.size(); ++q)
                want += inverse(p, q) * r.dense.y[index(q)];
            const R off = convert<R>((want - T(convert<G>(z(p)))).rounded());
            out.solver = math::max(out.solver, R(math::abs(off)));
        }
        out.overlap = Matrix<R>(k, k);
        for (Index q = 0; q < k; ++q)
            for (Index p = 0; p < k; ++p)
                out.overlap(p, q) = m.m.problem.overlap(p, q);
        Index next = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            out.relaxed[s] = x.relaxed_ao[s].clone();
            out.orbitals[s] = Matrix<R>(k, k);
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p)
                    out.orbitals[s](p, q) = r.orbitals.spins[s].coefficients(p, q);
            for (Index a = 1; a < k; ++a)
                out.z[s].push_back(z(next++)); // one occupied orbital
        }
    } catch (const Error& error) {
        out.error = error.what();
    }
    return out;
}

template <RealScalar R> void own(const Point<R>& x) {
    std::cout << "  " << scalar_traits<R>::name << ": ";
    if (!x.error.empty()) {
        std::cout << x.error << '\n';
        return;
    }
    std::cout << "S^2 " << text(x.spin_squared) << " lowest " << text(x.lowest) << " scaled "
              << text(x.scaled) << " estimated gate " << text(x.gate) << " flags " << x.negative
              << x.singular << " SCF " << x.iterations << " r_F " << text(x.coupling) << " steps "
              << x.steps << " s_z " << text(x.residual) << " max|z| " << text(x.largest)
              << " solver " << text(x.solver) << '\n';
}
template <RealScalar Narrow, RealScalar Wide>
void compare(const Point<Narrow>& a, const Point<Wide>& b) {
    if (!a.error.empty() || !b.error.empty())
        return;
    const Index k = b.overlap.rows();
    // c^T S c' of orbital p of spin s and the same orbital of spin t of the wider run.
    const auto matched = [&](std::size_t s, std::size_t t, Index p) -> Wide {
        Wide sum(0);
        for (Index q = 0; q < k; ++q)
            for (Index m = 0; m < k; ++m)
                sum += convert<Wide>(a.orbitals[s](m, p)) * b.overlap(m, q) * b.orbitals[t](q, p);
        return sum;
    };
    // The sign of an orbital in the guess decides which spin is on the first atom.
    const auto weight = [&](std::size_t turn) -> Wide {
        return Wide(math::abs(matched(0, turn, 0)) + math::abs(matched(1, 1 - turn, 0)));
    };
    const std::size_t turn = weight(0) >= weight(1) ? 0 : 1;
    Wide dz(0), dd(0), least(1);
    for (std::size_t s = 0; s < 2; ++s) {
        const std::size_t t = turn == 0 ? s : 1 - s;
        const Wide hole = matched(s, t, 0);
        least = math::min(least, Wide(math::abs(hole)));
        for (Index p = 1; p < k; ++p) {
            const Wide particle = matched(s, t, p);
            least = math::min(least, Wide(math::abs(particle)));
            const Wide sign((hole < Wide(0)) == (particle < Wide(0)) ? 1 : -1);
            dz = math::max(dz, Wide(math::abs(Wide(sign * convert<Wide>(a.z[s][index(p - 1)]) -
                                                   b.z[t][index(p - 1)]))));
        }
        for (Index q = 0; q < k; ++q)
            for (Index p = 0; p < k; ++p)
                dd = math::max(dd, Wide(math::abs(Wide(convert<Wide>(a.relaxed[s](p, q)) -
                                                       b.relaxed[t](p, q)))));
    }
    std::cout << "    apart from " << scalar_traits<Wide>::name << ": z " << text(dz) << ", of max "
              << text(Wide(dz / b.largest)) << ", overlap 1-" << text(Wide(Wide(1) - least))
              << ", D " << text(dd) << ", E_raw " << text(Wide(convert<Wide>(a.raw) - b.raw))
              << ", E_rc " << text(Wide(convert<Wide>(a.corrected) - b.corrected)) << '\n';
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        if (argc != 2)
            throw std::runtime_error("wrong arguments");
        basis::DataLocation library;
        library.environment_value = argv[1];
        // The distance where the lowest eigenvalue of the UHF matrix at the RHF solution is zero.
        Real64 low = Real64(3) / 2, high = 4;
        for (int step = 0; step < 40; ++step) {
            const Real64 middle = (low + high) / 2;
            const Molecule<Binary64> m(stretched(format_decimal(middle), scf::Method::uhf), library,
                                       true, "6-31g");
            const Response<Binary64> r(m, 0);
            (Spectrum<Binary64>(r.dense).values(0) > 0 ? low : high) = middle;
        }
        std::cout << "H2 6-31g, the solutions part at " << format_decimal(low) << " bohr\n";
        Real64 beyond = 1;
        for (int power = 0; power <= 7; ++power) {
            const std::string distance = format_decimal(low + beyond);
            std::cout << "beyond by " << text(beyond) << " bohr\n";
            const auto a = point<Binary32>(distance, library);
            const auto b = point<Binary64>(distance, library);
            own(a);
            compare(a, b);
            own(b);
#if defined(MAHOQC_ENABLE_BINARY128)
            const auto c = point<Binary128>(distance, library);
            compare(b, c);
            own(c);
#if defined(MAHOQC_ENABLE_MPFR)
            const auto d = point<MultiPrecision>(distance, library);
            compare(c, d);
            own(d);
#endif
#endif
            beyond /= 10;
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

// Numbers for docs/verification/cc-gradients.md; it judges nothing and is not a test.
//
// Usage: measure_cc_triples_gradient time N O ROUNDS
//   The processor time of the contributions of the triples to a gradient beside that of their
//   energy, closed shell. The data are random numbers of ordinary size.
// Usage: measure_cc_triples_gradient passes binary32|binary64|binary128|mpfr BASIS_DATA
//   For converged molecules the difference of the energies of both passes, and of the first one
//   from evaluate_triples, against the limit of the design.
#include "../src/triples_particles.hpp"
#include "closed_model.hpp"
#include "molecule.hpp"

#include <ctime>
#include <iomanip>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using namespace mahoqc::cc::detail::triples_kernel;

void times(const std::string& n_text, const std::string& o_text, const std::string& rounds) {
    using R = std::type_identity_t<Binary64>;
    const Index n = std::stoll(n_text), o = std::stoll(o_text), v = n - o;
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
    const auto space = reduced(blocks);
    const auto t = reduced(p.t);
    constexpr Index any = std::numeric_limits<Index>::max();
    const auto seconds = [](auto&& action) -> R {
        const std::clock_t start = std::clock();
        action();
        return R(std::clock() - start) / R(CLOCKS_PER_SEC);
    };
    std::cout << std::setprecision(4);
    for (int round = 0; round < std::stoi(rounds); ++round) {
        cc::detail::TriplesParts<R> energy;
        const R alone =
            seconds([&] { energy = cc::detail::evaluate_triples<R>(space, backend, t, any, {}); });
        Index peak = 0;
        R first(0), second(0), limit(0);
        const R all = seconds([&] {
            const auto r = triples_derivative<R>(space, backend, t, WeightStorage::averaged, any, 0,
                                                 R(pass_limit_factor));
            peak = r.peak_bytes;
            first = r.correction;
            second = r.second_energy;
            limit = r.energy_limits[0];
        });
        // The steps that can be made alone.
        cc::detail::Counter counter(any, any);
        HoleTriples<R> kernel(space, backend, t, counter);
        {
            cc::detail::Array<R> work(counter, kernel.block_workspace());
            kernel.blocks(work.span());
        }
        std::optional<PackedParticles<R>> packed;
        const R making = seconds([&] { packed.emplace(space, backend, counter); });
        DensitySum<R> density(space, counter);
        const R particles =
            seconds([&] { ParticlePass<R>(space, kernel, *packed, t, density, counter).run(); });
        std::cout << "n " << n << " o " << o << ": energy alone " << alone << " s; derivative "
                  << all << " s, ratio " << all / alone << ", of which integrals " << making
                  << " s, particles " << particles << " s; peak bytes " << peak << "; E(T) off by "
                  << math::abs(R(first - energy.correction)) << ", passes by "
                  << math::abs(R(second - first)) << " of " << limit << ", E(T) " << first
                  << std::endl;
    }
}

template <RealScalar R> void passes(const basis::DataLocation& library) {
    constexpr Index any = std::numeric_limits<Index>::max();
    const Recipe water = water_recipe("1.5152608290494988718", "1.0499011965171891144");
    // MPFR in a minimal basis, for the time.
    const std::string set = scalar_traits<R>::precision() > 113 ? "sto-3g" : "6-31g";
    const auto measure = [&](const Recipe& r, scf::Method method, Formulation form,
                             const std::string& basis, const std::string& what) -> void {
        const Molecular<R> m(r, Setup{method, 0, false, form, &library, basis});
        SolverOptions<R> options;
        options.residual = cc::default_residual<R>(m.space().spins[0].fock.rows());
        options.energy_change = options.residual;
        options.memory_limit = any;
        const auto s = solve(m.space(), m.backend, options);
        const auto a = triples_derivative<R>(m.space(), m.backend, s.amplitudes,
                                             WeightStorage::averaged, any, 0, R(pass_limit_factor));
        const auto b = cc::detail::evaluate_triples<R>(m.space(), m.backend, s.amplitudes, any, {});
        const auto number = [](const R& x) {
            std::ostringstream out;
            out << std::setprecision(2) << std::scientific;
            const std::string all = format_decimal(x);
            const auto e = all.find('e');
            out << all.substr(0, std::min<std::size_t>(e, x < R(0) ? 5 : 4)) << all.substr(e);
            return out.str();
        };
        const auto share = [&](const R& x, const R& y, std::size_t k) -> std::string {
            return number(R(math::abs(R(x - y)) / a.energy_limits[k]));
        };
        std::cout << "| " << scalar_traits<R>::name << " | " << what << ", " << basis << " | "
                  << number(a.correction) << " | " << number(a.energy_limits[0]) << " | "
                  << share(a.second_energy, a.correction, 0) << " | "
                  << share(a.correction, b.correction, 0) << " | "
                  << share(a.connected, b.connected, 1) << ' ' << share(a.singles, b.singles, 2)
                  << ' ' << share(a.fock, b.fock, 3) << " |" << std::endl;
    };
    measure(water, scf::Method::rhf, Formulation::closed_shell, set, "water, closed shell");
    measure(water, scf::Method::rhf, Formulation::spin_orbital, set, "water, spin blocks");
    measure(recipe("oh"), scf::Method::uhf, Formulation::spin_orbital, set, "OH, UHF");
    measure(recipe("oh"), scf::Method::rohf, Formulation::spin_orbital, set, "OH, ROHF");
    if (scalar_traits<R>::precision() == 53) {
        measure(water, scf::Method::rhf, Formulation::closed_shell, "cc-pvdz",
                "water, closed shell");
        measure(recipe("ch3"), scf::Method::rohf, Formulation::spin_orbital, "cc-pvdz",
                "CH3, ROHF");
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string mode = argc > 1 ? argv[1] : "", type = argc > 2 ? argv[2] : "";
        if (mode == "time" && argc == 5) {
            times(argv[2], argv[3], argv[4]);
            return 0;
        }
        check(mode == "passes" && argc == 4, "usage: see the head of the source");
        basis::DataLocation library;
        library.environment_value = argv[3];
        if (type == "binary32") {
            passes<std::type_identity_t<Binary32>>(library);
        } else if (type == "binary64") {
            passes<std::type_identity_t<Binary64>>(library);
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary128") {
            passes<std::type_identity_t<Binary128>>(library);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            passes<std::type_identity_t<MultiPrecision>>(library);
#endif
        } else {
            check(false, "unknown type " + type);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

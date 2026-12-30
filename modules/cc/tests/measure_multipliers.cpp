// The residual of the multipliers that rounding allows, and the number of evaluations beside
// that of the amplitudes, for the molecules of docs/verification/cc.md, "Residual threshold of
// binary32", up to 60 functions. It prints rows of docs/verification/cc-gradients.md, "Part B:
// results", and judges nothing; it is not a test.
//
// Usage: measure_cc_multipliers binary32|binary64 BASIS_DATA
#include "../src/multipliers.hpp"
#include "molecule.hpp"

#include <iomanip>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;

struct System {
    std::string basis;
    Recipe recipe;
};

std::string text(Index x) {
    const Index size = x < 0 ? -x : x;
    const std::string digits = std::to_string(size + 100000); // four digits after a filler
    return (x < 0 ? "-" : "") + std::to_string(size / 10000) + '.' +
           digits.substr(digits.size() - 4);
}

// Coordinates are integers in units of 1/10000 bohr.
std::vector<System> systems() {
    using enum scf::Method;
    const std::string large = "cc-pvdz", small = "6-31g";
    std::vector<System> all;
    const auto add = [&](const std::string& basis, const std::string& name,
                         const std::vector<std::pair<std::string, std::array<Index, 3>>>& atoms,
                         Index a, Index b, scf::Method method = rhf, Index core = 0) {
        Recipe r{name, {}, {}, 0, a, b, method, core};
        for (const auto& [element, at] : atoms) {
            r.atoms.push_back({element, {text(at[0]), text(at[1]), text(at[2])}});
        }
        all.push_back({basis, r});
    };
    using Atoms = std::vector<std::pair<std::string, std::array<Index, 3>>>;
    const auto waters = [](int k) {
        Atoms r;
        for (int i = 0; i < k; ++i) {
            const Index x = i % 2 * 7000, y = 57000 * i;
            r.push_back({"O", {x, y, 0}});
            r.push_back({"H", {x + 14300, y, 11100}});
            r.push_back({"H", {x - 14300, y, 11100}});
        }
        return r;
    };
    const auto hydrogens = [](int k) {
        Atoms r;
        for (int i = 0; i < k; ++i) {
            r.push_back({"H", {i % 2 * 5000, 45000 * i, 0}});
            r.push_back({"H", {i % 2 * 5000, 45000 * i, 14000}});
        }
        return r;
    };
    const auto chain = [](int k) {
        Atoms r;
        Index z = 0;
        for (int i = 0; i < k; ++i) {
            r.push_back({"H", {0, 0, z}});
            z += i % 2 == 0 ? 20000 : 16000;
        }
        return r;
    };
    const auto pair = [](const char* a, const char* b, Index z) {
        return Atoms{{a, {0, 0, 0}}, {b, {0, 0, z}}};
    };
    const auto tetrahedron = [](const char* x, Index s) -> Atoms {
        return Atoms{{x, {0, 0, 0}},
                     {"H", {s, s, s}},
                     {"H", {s, -s, -s}},
                     {"H", {-s, s, -s}},
                     {"H", {-s, -s, s}}};
    };
    const auto bent = [](const char* x, Index y, Index z) -> Atoms {
        return Atoms{{x, {0, 0, 0}}, {"H", {y, 0, z}}, {"H", {-y, 0, z}}};
    };
    add(small, "H2O", waters(1), 5, 5);
    add(small, "N2", pair("N", "N", 20800), 7, 7);
    add(small, "2 H2O", waters(2), 10, 10);
    add(small, "4 H2O", waters(4), 20, 20);
    add(large, "Ne", {{"Ne", {0, 0, 0}}}, 5, 5);
    add(large, "HF", pair("F", "H", 17300), 5, 5);
    add(large, "LiH", pair("Li", "H", 30000), 2, 2);
    add(large, "OH", pair("O", "H", 18300), 5, 4, uhf);
    add(large, "H4 chain", chain(4), 2, 2);
    add(large, "HCl", pair("Cl", "H", 24100), 9, 9);
    add(large, "H2O", waters(1), 5, 5);
    add(large, "H2O, 1 frozen", waters(1), 5, 5, rhf, 1);
    add(large, "NH2", bent("N", 15100, 12000), 5, 4, rohf);
    add(large, "CO", pair("C", "O", 21300), 7, 7);
    add(large, "H2S", bent("S", 18200, 17500), 9, 9);
    add(large, "N2", pair("N", "N", 20800), 7, 7);
    add(large, "O2", pair("O", "O", 22800), 9, 7, uhf);
    add(large, "CH3",
        {{"C", {0, 0, 0}},
         {"H", {20400, 0, 0}},
         {"H", {-10200, 17667, 0}},
         {"H", {-10200, -17667, 0}}},
        5, 4, rohf);
    add(large, "H6 chain", chain(6), 3, 3);
    add(large, "CH4", tetrahedron("C", 11900), 5, 5);
    add(large, "SiH4", tetrahedron("Si", 16200), 9, 9);
    // The geometry of regressions/molecules/ethylene.xyz, rounded to this unit.
    add(large, "C2H4",
        {{"C", {12661, 0, 0}},
         {"C", {-12661, 0, 0}},
         {"H", {23055, 17574, 0}},
         {"H", {23055, -17574, 0}},
         {"H", {-23055, 17574, 0}},
         {"H", {-23055, -17574, 0}}},
        8, 8);
    add(large, "2 H2O", waters(2), 10, 10);
    add(large, "6 H2", hydrogens(6), 6, 6);
    return all;
}

// The largest residual of the last twenty rows of a run that cannot stop.
template <RealScalar Real, typename Rows> Real window(const Rows& rows) {
    Real most(0);
    for (std::size_t k = rows.size() - 20; k < rows.size(); ++k) {
        most = math::max(most, rows[k].residual);
    }
    return most;
}

template <RealScalar Real> void measure(const System& system, const basis::DataLocation& library) {
    const Recipe& r = system.recipe;
    const Molecular<Real> m(
        r, Setup{r.method, r.frozen_core, false, Formulation::automatic, &library, system.basis});
    const Index n = m.reference.orbitals[0].energies.size();
    const Real unit = scalar_traits<Real>::epsilon() * math::from_integer<Real>(n);
    SolverOptions<Real> o;
    o.residual = default_residual<Real>(n);
    const auto s = solve(m.space(), m.backend, o);
    MultiplierOptions<Real> with;
    with.residual = o.residual;
    const auto lambda = solve_multipliers(m.space(), m.backend, s.amplitudes, nullptr, with, 0);
    // Forty rows more than the default runs, of which the last twenty count: in binary64 the
    // residual falls for some rows more.
    o.residual = o.energy_change = with.residual = scalar_traits<Real>::smallest_normal();
    o.max_iterations = Index(s.history.size()) + 40;
    with.max_iterations = Index(lambda.history.size()) + 40;
    cc::detail::Trace<Real> trace;
    std::vector<MultiplierIteration<Real>> rows;
    const auto unfinished = [](auto&& run) {
        try {
            run();
        } catch (const Error& error) {
            check(error.kind() == ErrorKind::not_converged, error.what());
        }
    };
    unfinished([&] { cc::detail::solve<Real>(m.space(), m.backend, o, trace); });
    unfinished([&] {
        cc::detail::solve_multipliers(m.space(), m.backend, s.amplitudes, nullptr, with, 0, rows);
    });
    const Real t = window<Real>(trace.history), l = window<Real>(rows);
    std::cout << "| " << r.name << " | " << system.basis << " | " << n << " | " << s.history.size()
              << " | " << lambda.history.size() << std::setprecision(2) << " | "
              << math::convert<Real64>(Real(t / unit)) << " | "
              << math::convert<Real64>(Real(l / unit)) << " | "
              << math::convert<Real64>(Real(default_residual<Real>(n) / l)) << " |" << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc == 3, "usage: measure_cc_multipliers binary32|binary64 BASIS_DATA");
        basis::DataLocation library;
        library.environment_value = argv[2];
        std::cout << "| System | Basis | n | Evaluations t | lambda | Residual t / (e n) | "
                     "lambda / (e n) | Room of lambda |\n";
        for (const System& system : systems()) {
            if (argv[1] == std::string("binary32")) {
                measure<Binary32>(system, library);
            } else {
                measure<Binary64>(system, library);
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

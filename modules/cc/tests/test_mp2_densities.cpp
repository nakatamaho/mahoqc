// The densities of the second-order energy on molecules: docs/verification/mp2-gradients.md,
// "Tests of part A". The test is here because its molecules and their point groups come from
// the tests of this module; nothing of cc is compared.
#include "builder_check.hpp"
#include "density_budget.hpp"
#include "molecule.hpp"

#include "mahoqc/posthf/mp2_densities.hpp"

namespace {
using namespace mahoqc;
using cc::Formulation;
using cc::test::Molecular, cc::test::Recipe, cc::test::Setup;
using linalg::Matrix;
using posthf::KeptAmplitudes, posthf::Mp2Densities, posthf::Mp2Reference, posthf::Mp2Result,
    posthf::SpinReference;
using posthf::test::check, posthf::test::Shares;
using enum scf::Method;

struct Case {
    Recipe recipe;
    Index core;
};
const std::vector<Case>& cases() {
    const char *const x = "1.50021855902478644239847278871", *const z =
                                                                 "1.18905857789129001224275295872";
    static const std::vector<Case> all{
        {{"water",
          {{"O", {"0", "0", "0"}}, {"H", {"1.43", "1.11", "0"}}, {"H", {"-1.43", "1.11", "0"}}},
          {},
          0,
          5,
          5,
          rhf},
         1},
        {{"ammonia", // no symmetry
          {{"N", {"0", "0", "0"}},
           {"H", {"1.77", "0", "0.72"}},
           {"H", {"-0.85", "1.60", "0.65"}},
           {"H", {"-0.95", "-1.45", "0.80"}}},
          {},
          0,
          5,
          5,
          rhf},
         1},
        {{"methane",
          {{"C", {"0", "0", "0"}},
           {"H", {"1.18", "1.18", "1.18"}},
           {"H", {"-1.18", "-1.18", "1.18"}},
           {"H", {"-1.18", "1.18", "-1.18"}},
           {"H", {"1.18", "-1.18", "-1.18"}}},
          {},
          0,
          5,
          5,
          rhf},
         1},
        {{"oh", {{"O", {"0", "0", "0"}}, {"H", {"0", "0", "1.83"}}}, {}, 0, 5, 4, uhf}, 1},
        {{"o2", {{"O", {"0", "0", "0"}}, {"O", {"0", "0", "2.28"}}}, {}, 0, 9, 7, uhf}, 2},
        {{"nh2",
          {{"N", {"0", "0", "0"}}, {"H", {x, "0", z}}, {"H", {std::string("-") + x, "0", z}}},
          {},
          0,
          5,
          4,
          rohf},
         1}};
    return all;
}
const Case& named(std::string_view name) {
    for (const Case& c : cases())
        if (c.recipe.name == name)
            return c;
    throw std::runtime_error("no molecule " + std::string(name));
}

#if defined(MAHOQC_ENABLE_MPFR)
// As many functions as in the minimal basis, with one exponent each: the integrals of the
// contracted ones take over half a minute with 256 bits and sanitizers. The exponents are no
// published basis.
Case uncontracted(Case c) {
    for (Index atom = 0; atom < std::ssize(c.recipe.atoms); ++atom) {
        const bool hydrogen = c.recipe.atoms[static_cast<std::size_t>(atom)].element == "H";
        if (!hydrogen)
            for (const auto& [l, exponent] :
                 {std::pair{Index{0}, "14"}, {Index{0}, "0.6"}, {Index{1}, "0.7"}})
                c.recipe.shells.push_back({atom, l, exponent});
        else
            c.recipe.shells.push_back({atom, 0, "0.35"});
    }
    return c;
}
#endif

template <RealScalar R> Mp2Reference<R> borrowed(const Molecular<R>& m) {
    const auto group = m.group();
    return {m.problem, m.result, m.options, group.adapted, group.catalogue};
}

// Condition number of the retained overlap; no mode of these molecules is dropped.
template <RealScalar R> R condition(const Molecular<R>& m) {
    const auto& s = m.result.overlap_eigenvalues;
    check(m.result.coefficients.columns() == s.size(), "a dropped mode");
    return s(s.size() - 1) / s(0);
}

template <RealScalar R>
R closed_against_blocks(Shares<R>& shares, const Molecular<R>& m, const SpinReference<R>& ref,
                        const Mp2Densities<R>& x, const std::string& what) {
    using namespace posthf::test;
    SpinReference<R> blocks;
    blocks.method = uhf;
    for (int spin = 0; spin < 2; ++spin) {
        const auto& s = ref.spins.front();
        posthf::SpinOrbitals<R> set;
        set.coefficients = s.coefficients.clone();
        set.energies = s.energies.clone();
        set.fock = s.fock.clone();
        set.occupied = s.occupied;
        set.frozen = s.frozen;
        set.active = s.active;
        blocks.spins.push_back(std::move(set));
    }
    const auto y = posthf::mp2_densities<R>(blocks, m.problem);
    const Scales<R> scale = scales<R>(blocks, m.problem.eri, condition(m));
    const auto over = [&](const Matrix<R>& d, const Matrix<R>& theta, const Matrix<R>& c) {
        return over_functions(d, theta, c, ref.spins.front().occupied);
    };
    const Matrix<R>& c = ref.spins.front().coefficients;
    compare<R>(
        shares, over(sum(y.correction[0], y.correction[1]), sum(y.theta[0], y.theta[1]), c),
        over(x.correction[0], x.theta[0], c),
        over(sum(scale.d[0], scale.d[1]), sum(scale.theta[0], scale.theta[1]), magnitudes(c)),
        scale.factor, what + ", spin blocks");
    return scale.factor;
}

template <RealScalar R> void molecule(const Case& c, const basis::DataLocation& library) {
    Shares<R> shares;
    for (const bool symmetric : {false, true}) {
        const Molecular<R> m(c.recipe,
                             Setup{c.recipe.method, 0, symmetric, Formulation::spin_orbital,
                                   c.recipe.shells.empty() ? &library : nullptr, "sto-3g"});
        const R cond = condition(m);
        for (const Index core : {Index{0}, c.core}) {
            const std::string what =
                c.recipe.name + (symmetric ? ", symmetry" : "") + ", core " + std::to_string(core);
            const Mp2Result<R> energy = posthf::test::with_builder<R>(borrowed(m), {core});
            const SpinReference<R> ref = posthf::make_spin_reference<R>(borrowed(m), core);
            // The Fock matrices are those of the saved densities, with the sums of the SCF run.
            const auto f = scf::spin_fock<R>(m.problem, c.recipe.method, ref.spins.front().density,
                                             ref.spins.back().density, symmetric);
            check(posthf::test::same_matrix(f.alpha, ref.spins.front().fock_ao) &&
                      posthf::test::same_matrix(c.recipe.method == rhf ? f.alpha : f.beta,
                                                ref.spins.back().fock_ao),
                  what + ": Fock matrices over the functions");
            const auto x = posthf::mp2_densities<R>(ref, m.problem);
            const auto scale = posthf::test::scales<R>(ref, m.problem.eri, cond);
            posthf::test::identities<R>(
                shares, ref, x, scale, energy.open_shell ? energy.open_shell->singles : R(0),
                R(energy.same_spin + energy.opposite_spin), symmetric ? 1 : 0, what);
            for (const auto kept : {KeptAmplitudes::active, KeptAmplitudes::occupied})
                posthf::test::same(posthf::mp2_densities<R>(ref, m.problem, {kept, 64}), x,
                                   what + ", kept amplitudes");
            if (ref.spin_summed)
                closed_against_blocks(shares, m, ref, x, what);
            check(ref.spins.front().labels.empty() != symmetric, what + ": labels");
            std::cout << scalar_traits<R>::name << ' ' << what << ": E(2) "
                      << format_decimal(energy.correlation) << " D(0)f "
                      << format_decimal(x.measured.fock_contraction) << " residual "
                      << format_decimal(m.result.history.back().max_residual);
            if (symmetric) {
                const R unit = scalar_traits<R>::epsilon() * cond;
                std::cout << " group " << m.symmetric->group.name << " cond "
                          << format_decimal(cond) << " species/(e cond): D(0) "
                          << format_decimal(R(*x.measured.species_correction / unit)) << " Theta "
                          << format_decimal(R(*x.measured.species_theta / unit));
            }
            std::cout << std::endl;
        }
    }
    shares.print(c.recipe.name);
}

// The first open calibration: one molecule in two types, over the functions. Measured only.
template <RealScalar To, RealScalar From> Matrix<To> converted(const Matrix<From>& from) {
    Matrix<To> to(from.rows(), from.columns());
    for (Index j = 0; j < to.columns(); ++j)
        for (Index i = 0; i < to.rows(); ++i)
            to(i, j) = math::convert<To>(from(i, j));
    return to;
}
// Without symmetry a solution of a linear molecule that is not axial points in a direction that
// rounding decides. The turn about the axis z from one solution to the other is found from their
// densities P alone: twice its angle is the change of the direction (P_aa - P_bb, 2 P_ab) on the
// first atom, in the spin where this is larger. Functions a = 2 and b = 4 of each heavy atom of
// the minimal basis are its p functions across the axis; hydrogen comes last.
template <RealScalar R> struct Direction {
    R x{}, y{};
    explicit Direction(const Matrix<R>& p) : x(p(2, 2) - p(4, 4)), y(R(2) * p(2, 4)) {}
    R size() const { return math::sqrt(R(x * x + y * y)); }
};
template <RealScalar R> Matrix<R> turned(const Matrix<R>& from, const R& angle) {
    Matrix<R> turn(from.rows(), from.rows());
    for (Index i = 0; i < turn.rows(); ++i)
        turn(i, i) = 1;
    for (Index first = 2; first + 2 < turn.rows(); first += 5) {
        turn(first, first) = turn(first + 2, first + 2) = math::cos(angle);
        turn(first + 2, first) = math::sin(angle);
        turn(first, first + 2) = -math::sin(angle);
    }
    return posthf::test::product(turn, posthf::test::product(from, posthf::test::transposed(turn)));
}

template <RealScalar Narrow, RealScalar Wide>
void two_types(const Case& c, const basis::DataLocation& library, bool symmetric) {
    const Setup setup{c.recipe.method, 0, symmetric, Formulation::spin_orbital, &library, "sto-3g"};
    const Molecular<Narrow> a(c.recipe, setup);
    const Molecular<Wide> b(c.recipe, setup);
    const bool align = !symmetric && (c.recipe.name == "oh" || c.recipe.name == "o2");
    for (const Index core : {Index{0}, c.core}) {
        const auto p = posthf::make_spin_reference<Narrow>(borrowed(a), core);
        const auto q = posthf::make_spin_reference<Wide>(borrowed(b), core);
        const auto x = posthf::mp2_densities<Narrow>(p, a.problem);
        const auto y = posthf::mp2_densities<Wide>(q, b.problem);
        Wide angle(0), size(0);
        for (std::size_t set = 0; align && set < p.spins.size(); ++set) {
            const Direction<Wide> from(converted<Wide>(p.spins[set].density)),
                to(q.spins[set].density);
            if (from.size() > size) {
                size = from.size();
                angle = math::atan2(Wide(from.x * to.y - from.y * to.x),
                                    Wide(from.x * to.x + from.y * to.y)) /
                        Wide(2);
            }
        }
        std::array<Wide, 2> worst{}, after{};
        for (std::size_t set = 0; set < p.spins.size(); ++set) {
            const auto u = posthf::test::over_functions(
                x.correction[set], x.theta[set], p.spins[set].coefficients, p.spins[set].occupied);
            const auto v = posthf::test::over_functions(
                y.correction[set], y.theta[set], q.spins[set].coefficients, q.spins[set].occupied);
            const auto off = [&](const Matrix<Narrow>& s, const Matrix<Wide>& t, std::size_t kind) {
                const Matrix<Wide> before = converted<Wide>(s), then = turned(before, angle);
                for (Index j = 0; j < s.columns(); ++j)
                    for (Index i = 0; i < s.rows(); ++i) {
                        worst[kind] =
                            math::max(worst[kind], Wide(math::abs(Wide(before(i, j) - t(i, j)))));
                        after[kind] =
                            math::max(after[kind], Wide(math::abs(Wide(then(i, j) - t(i, j)))));
                    }
            };
            off(u.d, v.d, 0);
            off(u.theta_occupied, v.theta_occupied, 1);
            off(u.theta_virtual, v.theta_virtual, 1);
        }
        std::cout << scalar_traits<Narrow>::name << " against " << scalar_traits<Wide>::name << ' '
                  << c.recipe.name << (symmetric ? ", symmetry" : "") << ", core " << core
                  << ": SCF " << format_decimal(a.result.total) << ' '
                  << format_decimal(b.result.total) << " D(0) off by " << format_decimal(worst[0])
                  << " Theta C^T by " << format_decimal(worst[1]) << " residuals "
                  << format_decimal(a.result.history.back().max_residual) << ' '
                  << format_decimal(b.result.history.back().max_residual);
        if (align)
            std::cout << "; turned by "
                      << format_decimal(Wide(angle * Wide(180) / math::pi<Wide>()))
                      << " degrees: " << format_decimal(after[0]) << ' '
                      << format_decimal(after[1]);
        std::cout << '\n';
        check(math::is_finite(worst[0]) && math::is_finite(worst[1]), "two types");
    }
}
} // namespace

// Usage: test_mp2_density_molecules DATA_DIRECTORY
// binary32|binary64|binary128|mpfr|types NAME...
int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc > 3, "wrong arguments");
        basis::DataLocation library;
        library.environment_value = argv[1];
        const std::string_view mode = argv[2];
        for (int i = 3; i < argc; ++i) {
            const Case& c = named(argv[i]);
            if (mode == "binary32")
                molecule<Binary32>(c, library);
            else if (mode == "binary64")
                molecule<Binary64>(c, library);
            else if (mode == "types") {
                for (const bool symmetric : {false, true}) {
                    two_types<Binary32, Binary64>(c, library, symmetric);
#if defined(MAHOQC_ENABLE_BINARY128)
                    two_types<Binary64, Binary128>(c, library, symmetric);
#endif
                }
#if defined(MAHOQC_ENABLE_BINARY128)
            } else if (mode == "binary128") {
                molecule<Binary128>(c, library);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
            } else if (mode == "mpfr") {
                molecule<MultiPrecision>(uncontracted(c), library);
#endif
            } else
                check(false, "wrong mode");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

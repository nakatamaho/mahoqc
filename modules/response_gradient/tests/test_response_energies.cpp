// Two tests that go beyond the fixture, docs/verification/mp2-gradients.md, "Budgets of part B":
//   gradient  without a correlation part Omega is that of hf_gradient, also at a residual
//   order     RSP-EQ-011: for orbitals turned by theta kappa the error of E_raw is of the first,
//             that of E_rc of the second order in theta (RSP-EQ-109)
#include "comparison.hpp"
#include "model.hpp"
#include "views.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/scf_gradient/scf_gradient.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;

const JsonValue& named(const JsonValue& file, std::string_view name) {
    for (const auto& m : member(file, "models").elements())
        if (member(m, "name").string_value() == name)
            return m;
    throw std::runtime_error("no model " + std::string(name));
}

// hf_gradient takes S, h, the repulsion integrals and the determinant of the model. The molecule
// and its basis serve the derivative integrals alone: one s function on each of k hydrogen atoms.
template <RealScalar R> Matrix<R> gradient_density(const Model<R>& m) {
    io::SystemInput<R> input;
    input.charge = 0;
    input.multiplicity = 1 + m.k % 2;
    basis::BasisInput functions;
    functions.functions = basis::FunctionKind::cartesian;
    for (Index a = 0; a < m.k; ++a) {
        input.geometry.atoms.push_back({"H", {R(0), R(0), R(static_cast<int>(2 * a))}});
        functions.shells.push_back({a, 0, {"0.5"}, {"1"}, "basis"});
    }
    const system::Molecule<R> molecule = system::make_molecule(input);
    basis::DataUse use;
    const basis::BasisSet<R> set =
        basis::make_basis_set(molecule, functions, basis::DataLocation{}, use);
    scf::ScfResult<R> result;
    result.density = m.spins.front().density.clone();
    add(result.density, m.spins.back().density);
    result.coefficients = m.spins.front().c.clone();
    if (m.method == scf::Method::uhf)
        result.unrestricted.emplace(m.spins[0].density.clone(), m.spins[1].density.clone(),
                                    m.spins[1].c.clone(), m.spins[1].levels.clone(), R(0));
    const auto problem = m.problem();
    const scf_gradient::GradientProblem<R> gradient{
        molecule,
        set,
        basis::FunctionKind::cartesian,
        problem,
        result,
        m.method,
        number<R>(member(member(m.json, "overlap_modes"), "cutoff").string_value())};
    return scf_gradient::hf_gradient(gradient).energy_weighted_density.clone();
}

template <RealScalar R> void gradient(const JsonValue& file) {
    posthf::test::Shares<R> shares;
    for (const char* name : {"rhf-residual", "uhf-dropped"}) {
        Model<R> m(named(file, name));
        for (auto& s : m.spins) {
            s.correction = Matrix<R>(m.n, m.n);
            s.theta = Matrix<R>(m.k, m.n);
        }
        const auto x = m.run();
        const Propagation own(m.orbitals(), m.densities(), m.problem(),
                              math::convert<Binary64>(m.condition), epsilon64<R>());
        shares.matrices("Omega against hf_gradient", x.energy_weighted, gradient_density(m),
                        wide<R>(own.reference()), scalar_traits<R>::epsilon(), name);
    }
    shares.print("no correlation");
}

#if defined(MAHOQC_ENABLE_MPFR)
using Wide = std::type_identity_t<MultiPrecision>;
struct Energies {
    Wide raw, corrected;
};
// The determinant of a model with C exp(-theta kappa) in place of C: orbitals that are canonical
// inside the spaces again, densities of MP2, response.
Energies turned(const JsonValue& json, const Wide& theta) {
    using R = Wide;
    const Model<R> m(json);
    const auto problem = m.problem();
    posthf::SpinReference<R> ref;
    ref.method = m.method;
    ref.spin_summed = m.spin_summed;
    for (std::size_t set = 0; set < m.spins.size(); ++set) {
        const SpinData<R>& s = m.spins[set];
        Matrix<R> kappa(m.n, m.n), turn(m.n, m.n), power(m.n, m.n);
        for (Index i = 0; i < s.occupied; ++i)
            for (Index a = s.occupied; a < m.n; ++a) {
                // Chosen before the first run: no element is zero.
                const int x =
                    static_cast<int>((3 * a + 5 * i + 2 * static_cast<Index>(set)) % 7) - 3;
                kappa(a, i) = R(2 * x + 1) / R(4);
                kappa(i, a) = -kappa(a, i);
            }
        for (Index p = 0; p < m.n; ++p)
            turn(p, p) = power(p, p) = R(1);
        for (int order = 1; order <= 12; ++order) {
            power = sums(power, kappa);
            for (Index q = 0; q < m.n; ++q)
                for (Index p = 0; p < m.n; ++p) {
                    power(p, q) *= -theta / R(order);
                    turn(p, q) += power(p, q);
                }
        }
        posthf::SpinOrbitals<R> to;
        to.coefficients = sums(s.c, turn);
        to.occupied = s.occupied;
        const Matrix<R> filled = posthf::test::columns(to.coefficients, 0, s.occupied);
        to.density = sums(filled, posthf::test::transposed(filled));
        // The core has the lowest levels of its spin.
        for (Index i = 0; i < s.occupied; ++i)
            (i < std::ssize(s.frozen) ? to.frozen : to.active).push_back(i);
        ref.spins.push_back(std::move(to));
    }
    auto f = scf::spin_fock<R>(problem, m.method, ref.spins.front().density,
                               ref.spins.back().density, true);
    for (std::size_t set = 0; set < ref.spins.size(); ++set) {
        auto& s = ref.spins[set];
        s.fock_ao = std::move(set ? f.beta : f.alpha);
        const auto over = [&] {
            return sums(posthf::test::transposed(s.coefficients), sums(s.fock_ao, s.coefficients));
        };
        const auto canonical = scf::canonicalize<R>({}, over(), s.occupied, {}, "turned orbitals");
        s.coefficients = sums(s.coefficients, canonical.rotation);
        s.energies = canonical.energies.clone();
        s.fock = over();
    }
    ref.measured.gap = m.gap;
    ref.measured.orbital_gradient = m.orbital_gradient;
    const auto x = posthf::mp2_densities<R>(ref, problem);
    const auto relaxed = relaxed_densities<R>(views(ref), views(x), problem, m.reduction, nullptr,
                                              default_response_options<R>());
    // MPG-EQ-004: without singles the doubles energy is minus the sum of D(0) f.
    const R raw = f.one_electron + f.two_electron - x.measured.fock_contraction;
    return {raw, R(raw + relaxed.energy_correction)};
}

void order(const JsonValue& file) {
    using R = Wide;
    for (const char* name :
         {"rhf-2-2", "rhf-core", "uhf-3-2", "uhf-3-2-core", "uhf-unequal-cores"}) {
        const JsonValue& json = named(file, name);
        const Energies exact = turned(json, R(0));
        const R energy = number<R>(member(member(json, "energies"), "corrected").string_value()),
                near = math::abs(R(exact.raw - energy));
        check(near <= math::integer_power(R(R(1) / R(2)), Index(240)) &&
                  math::abs(R(exact.corrected - energy)) <=
                      math::integer_power(R(R(1) / R(2)), Index(180)),
              std::string(name) + ": energy of the fixture");
        std::vector<Energies> off;
        for (int bits = 60; bits <= 62; ++bits) {
            const Energies e = turned(json, math::integer_power(R(R(1) / R(2)), Index(bits)));
            off.push_back({R(e.raw - exact.raw), R(e.corrected - exact.raw)});
        }
        std::cout << name << ": errors at the first angle "
                  << format_decimal(convert<Binary64>(off[0].raw)) << ' '
                  << format_decimal(convert<Binary64>(off[0].corrected)) << ", ratios";
        const R width = R(1) / R(100);
        for (std::size_t i = 0; i < 2; ++i) {
            const R first = off[i].raw / off[i + 1].raw,
                    second = off[i].corrected / off[i + 1].corrected;
            std::cout << ' ' << format_decimal(convert<Binary64>(first)) << ' '
                      << format_decimal(convert<Binary64>(second));
            check(math::abs(R(first - R(2))) <= width,
                  std::string(name) + ": E_raw is not of order one");
            check(math::abs(R(second - R(4))) <= width,
                  std::string(name) + ": E_rc is not of order two");
        }
        std::cout << '\n';
    }
}
#endif
} // namespace

// Usage: test_response_energies FIXTURE gradient|order binary|256|512
int main(int argc, char** argv) {
    try {
        check(argc == 4, "wrong arguments");
        const std::string_view part = argv[2], type = argv[3];
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue file = io::read_json_file(argv[1]);
        if (type == "binary") {
            check(part == "gradient", "wrong arguments");
            gradient<Binary32>(file);
            gradient<Binary64>(file);
#if defined(MAHOQC_ENABLE_BINARY128)
            gradient<Binary128>(file);
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        if (part == "gradient")
            gradient<MultiPrecision>(file);
        else
            order(file);
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

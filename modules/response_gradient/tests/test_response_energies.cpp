// Two tests that go beyond the fixtures, docs/verification/mp2-gradients.md, "Budgets of part B"
// and "Budgets of part B2":
//   gradient  without a correlation part Omega is that of hf_gradient, also at a residual
//   order     RSP-EQ-011 and RSP-EQ-019: for orbitals turned by theta kappa the error of E_raw is
//             of the first, that of E_rc of the second order in theta (RSP-EQ-109, RSP-EQ-119). A
//             closed shell given as ROHF differs from RHF in the first order of the residual, and
//             from itself without singles in the second (RSP-EQ-120)
#include "comparison.hpp"
#include "model.hpp"
#include "views.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/scf_gradient/scf_gradient.hpp"

#include <functional>
#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;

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
    if (m.method == scf::Method::rohf) {
        result.coefficients = m.common.c.clone();
        result.restricted_open.emplace(m.spins[0].density.clone(), m.spins[1].density.clone(),
                                       R(0));
    }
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

template <RealScalar R> void gradient(const JsonValue& file, const JsonValue& open) {
    posthf::test::Shares<R> shares;
    std::vector<const JsonValue*> models{&named(file, "rhf-residual"), &named(file, "uhf-dropped")};
    for (const auto& m : member(open, "models").elements())
        if (!member(m, "stationary").boolean_value())
            models.push_back(&m);
    check(models.size() == 9, "models at a residual");
    for (const JsonValue* json : models) {
        Model<R> m(*json);
        for (auto& s : m.spins) {
            s.correction = Matrix<R>(m.n, m.n);
            s.theta = Matrix<R>(m.k, m.n);
        }
        const auto x = m.run();
        const Propagation own(m.orbitals(), m.densities(), m.problem(),
                              math::convert<Binary64>(m.condition), epsilon64<R>());
        shares.matrices("Omega against hf_gradient", x.energy_weighted, gradient_density(m),
                        wide<R>(own.reference()), scalar_traits<R>::epsilon(), m.name);
    }
    shares.print("no correlation");
}

#if defined(MAHOQC_ENABLE_MPFR)
using Wide = std::type_identity_t<MultiPrecision>;
struct Energies {
    Wide raw, corrected;
};
// exp(-theta kappa)
Matrix<Wide> exponential(const Matrix<Wide>& kappa, const Wide& theta) {
    const Index n = kappa.rows();
    Matrix<Wide> turn(n, n), power(n, n);
    for (Index p = 0; p < n; ++p)
        turn(p, p) = power(p, p) = Wide(1);
    for (int order = 1; order <= 12; ++order) {
        power = sums(power, kappa);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                power(p, q) *= -theta / Wide(order);
                turn(p, q) += power(p, q);
            }
    }
    return turn;
}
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
        Matrix<R> kappa(m.n, m.n);
        for (Index i = 0; i < s.occupied; ++i)
            for (Index a = s.occupied; a < m.n; ++a) {
                // Chosen before the first run: no element is zero.
                const int x =
                    static_cast<int>((3 * a + 5 * i + 2 * static_cast<Index>(set)) % 7) - 3;
                kappa(a, i) = R(2 * x + 1) / R(4);
                kappa(i, a) = -kappa(a, i);
            }
        posthf::SpinOrbitals<R> to;
        to.coefficients = sums(s.c, exponential(kappa, theta));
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

// The common orbitals of a model turned in the same way, as a determinant of ROHF or, for a closed
// shell, of RHF; the semicanonical step is exact for every determinant. The densities of RHF and
// of ROHF, there the sum over the spins, are returned with the energies.
struct Turned {
    Energies energies;
    Matrix<Wide> relaxed;
};
Turned turned_common(const JsonValue& json, const Wide& theta, scf::Method method,
                     bool singles = true) {
    using R = Wide;
    const Model<R> m(json);
    const auto problem = m.problem();
    const Index closed = m.common.closed, occupied = closed + m.common.open;
    const auto of_class = [&](Index p) -> int { return (p >= closed) + (p >= occupied); };
    Matrix<R> kappa(m.n, m.n);
    for (Index p = 0; p < m.n; ++p)
        for (Index r = p; r < m.n; ++r)
            if (of_class(r) != of_class(p)) {
                // Chosen before the first run: no element is zero.
                kappa(r, p) = R(2 * (static_cast<int>((3 * r + 5 * p) % 7) - 3) + 1) / R(4);
                kappa(p, r) = -kappa(r, p);
            }
    posthf::SpinReference<R> ref;
    ref.method = method;
    ref.spin_summed = method == scf::Method::rhf;
    const Matrix<R> c = sums(m.common.c, exponential(kappa, theta));
    std::array<Matrix<R>, 2> density;
    for (std::size_t s = 0; s < 2; ++s) {
        const Matrix<R> filled = posthf::test::columns(c, 0, m.spins[s].occupied);
        density[s] = sums(filled, posthf::test::transposed(filled));
    }
    auto f = scf::spin_fock<R>(problem, method, density[0], density[1], true);
    for (std::size_t s = 0; s < (ref.spin_summed ? 1U : 2U); ++s) {
        posthf::SpinOrbitals<R> to;
        to.occupied = m.spins[s].occupied;
        to.density = std::move(density[s]);
        to.fock_ao = std::move(s ? f.beta : f.alpha);
        const auto over = [&](const Matrix<R>& x) {
            return sums(posthf::test::transposed(x), sums(to.fock_ao, x));
        };
        auto step = scf::canonicalize<R>({}, over(c), to.occupied, {}, "turned orbitals");
        to.coefficients = sums(c, step.rotation);
        to.energies = std::move(step.energies);
        to.fock = over(to.coefficients);
        if (!ref.spin_summed)
            to.rotation = std::move(step.rotation);
        // The core has the lowest levels of its spin.
        for (Index i = 0; i < to.occupied; ++i)
            (i < std::ssize(m.spins[s].frozen) ? to.frozen : to.active).push_back(i);
        ref.spins.push_back(std::move(to));
    }
    if (!ref.spin_summed)
        ref.common = {c.clone(), {}, closed, m.common.open, m.common.virtuals};
    ref.measured.gap = m.gap;
    ref.measured.orbital_gradient = m.orbital_gradient;
    auto x = posthf::mp2_densities<R>(ref, problem);
    // MPG-EQ-004: the sum of D(0) f is E_S - E_D, and E_S is that of t f over the pairs i, a.
    R single(0);
    for (std::size_t s = 0; s < x.singles.size(); ++s)
        for (Index a = 0; a < x.singles[s].columns(); ++a)
            for (Index i = 0; i < x.singles[s].rows(); ++i)
                single += x.singles[s](i, a) * ref.spins[s].fock(i, ref.spins[s].occupied + a);
    for (std::size_t s = 0; !singles && s < x.correction.size(); ++s)
        for (Index q = 0; q < m.n; ++q)
            for (Index p = 0; p < m.n; ++p)
                if ((p < ref.spins[s].occupied) != (q < ref.spins[s].occupied))
                    x.correction[s](p, q) = R(0);
    const auto relaxed = relaxed_densities<R>(views(ref), views(x), problem, m.reduction, nullptr,
                                              default_response_options<R>());
    const R raw = f.one_electron + f.two_electron + R(2) * single - x.measured.fock_contraction;
    Turned out{{raw, R(raw + relaxed.energy_correction)}, relaxed.relaxed_ao[0].clone()};
    if (!ref.spin_summed)
        add(out.relaxed, relaxed.relaxed_ao[1]);
    return out;
}

Wide power_of_two(int bits) { return math::integer_power(Wide(Wide(1) / Wide(2)), Index(bits)); }

// The orders one and two of the errors of both energies, from three angles.
void orders(const JsonValue& json, const std::function<Energies(const Wide&)>& at_angle) {
    using R = Wide;
    const std::string name = member(json, "name").string_value();
    const Energies exact = at_angle(R(0));
    const R energy = number<R>(member(member(json, "energies"), "corrected").string_value()),
            near = math::abs(R(exact.raw - energy));
    check(near <= power_of_two(240) && math::abs(R(exact.corrected - energy)) <= power_of_two(180),
          name + ": energy of the fixture");
    std::vector<Energies> off;
    for (int bits = 60; bits <= 62; ++bits) {
        const Energies e = at_angle(power_of_two(bits));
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
        check(math::abs(R(first - R(2))) <= width, name + ": E_raw is not of order one");
        check(math::abs(R(second - R(4))) <= width, name + ": E_rc is not of order two");
    }
    std::cout << '\n';
}

// The element of a difference of two densities that is largest at the first angle, there and at
// the next two: the ratios of both halvings.
void density_order(const std::string& name, const std::vector<Matrix<Wide>>& a,
                   const std::vector<Matrix<Wide>>& b, int wanted) {
    using R = Wide;
    Index row = 0, column = 0;
    const auto apart = [&](std::size_t i, Index p, Index q) -> R {
        return R(a[i](p, q) - b[i](p, q));
    };
    for (Index q = 0; q < a[0].columns(); ++q)
        for (Index p = 0; p < a[0].rows(); ++p)
            if (math::abs(apart(0, p, q)) > math::abs(apart(0, row, column))) {
                row = p;
                column = q;
            }
    std::cout << name << ": largest " << format_decimal(convert<Binary64>(apart(0, row, column)))
              << ", ratios";
    for (std::size_t i = 0; i < 2; ++i) {
        const R ratio = apart(i, row, column) / apart(i + 1, row, column);
        std::cout << ' ' << format_decimal(convert<Binary64>(ratio));
        check(math::abs(R(ratio - R(wanted))) <= R(1) / R(100), name + ": another order");
    }
    std::cout << '\n';
}

void order(const JsonValue& file, const JsonValue& open) {
    using enum scf::Method;
    for (const char* name :
         {"rhf-2-2", "rhf-core", "uhf-3-2", "uhf-3-2-core", "uhf-unequal-cores"}) {
        const JsonValue& json = named(file, name);
        orders(json, [&](const Wide& theta) { return turned(json, theta); });
    }
    for (const char* name : {"rohf-4-2-core", "rohf-unequal-cores", "rohf-three-open"}) {
        const JsonValue& json = named(open, name);
        orders(json, [&](const Wide& theta) { return turned_common(json, theta, rohf).energies; });
    }
    for (const char* name : {"rohf-closed", "rohf-closed-dropped"}) {
        const JsonValue& json = named(open, name);
        std::vector<Matrix<Wide>> own, closed, without;
        for (int bits = 60; bits <= 62; ++bits) {
            const Wide theta = power_of_two(bits);
            own.push_back(turned_common(json, theta, rohf).relaxed.clone());
            closed.push_back(turned_common(json, theta, rhf).relaxed.clone());
            without.push_back(turned_common(json, theta, rohf, false).relaxed.clone());
        }
        density_order(std::string(name) + " against RHF", own, closed, 2);
        density_order(std::string(name) + " against itself without singles", own, without, 4);
    }
}
#endif
} // namespace

// Usage: test_response_energies FIXTURE ROHF_FIXTURE gradient|order binary|256|512
int main(int argc, char** argv) {
    try {
        check(argc == 5, "wrong arguments");
        const std::string_view part = argv[3], type = argv[4];
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue file = io::read_json_file(argv[1]), open = io::read_json_file(argv[2]);
        if (type == "binary") {
            check(part == "gradient", "wrong arguments");
            gradient<Binary32>(file, open);
            gradient<Binary64>(file, open);
#if defined(MAHOQC_ENABLE_BINARY128)
            gradient<Binary128>(file, open);
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        if (part == "gradient")
            gradient<MultiPrecision>(file, open);
        else
            order(file, open);
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

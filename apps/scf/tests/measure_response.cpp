// Prints the numbers from which the settings of the orbital response were calibrated, recorded in
// docs/verification/mp2-gradients.md, "Part B, step 2: results"; not a test.
//
// Usage: measure_response INPUT.json 2> table
// The input is one of mahoqc-mp2 for RHF or UHF; the calculation goes on after the SCF with the
// densities of MP2 and the response equation. Every line begins with a word that names the table:
//   run        the response as the module does it
//   gaps       number of the differences e_a - e_i, the smallest one, and how many are below 0.1
//              and 0.3 hartree in magnitude: a floor of the preconditioner acts on such ones only
//   floor      steps, outcome and residual for each floor m_0 of the preconditioner
//   threshold  outcome and residual for the default threshold divided by powers of four and
//              several limits of the steps
//   flags      eigenvalue of A nearest to zero and lowest one, and the two observations for
//              several resolutions: for y and for y with a component along these two vectors, with
//              100 steps, the limit when the record was made
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/posthf/mp2_densities.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"

#include "equation.hpp"

#include <array>
#include <iomanip>
#include <optional>
#include <sstream>
#include <string_view>

namespace {
constexpr std::string_view program_name = "mahoqc-mp2";
constexpr std::array<std::string_view, 1> restart_programs{"mahoqc-scf"};
constexpr std::string_view restart_source_description = "mahoqc-scf";
} // namespace

#include "../../common/scf_driver.hpp"

#include "views.hpp"

namespace {
namespace response = mahoqc::response_gradient;
using mahoqc::linalg::SolverOutcome;

template <mahoqc::RealScalar R> std::string text(const R& x) {
    std::ostringstream out;
    out << std::scientific << std::setprecision(1) << mahoqc::math::convert<mahoqc::Binary64>(x);
    return out.str();
}
const char* name(SolverOutcome outcome) {
    switch (outcome) {
    case SolverOutcome::solved:
        return "solved";
    case SolverOutcome::not_converged:
        return "not_converged";
    case SolverOutcome::no_progress:
        return "no_progress";
    default:
        return "invalid_arithmetic";
    }
}

template <mahoqc::RealScalar R> void measure(const ScfContext<R>& ctx, Index core) {
    using Vector = mahoqc::linalg::Vector<R>;
    namespace math = mahoqc::math;
    const auto& sp = ctx.spatial;
    const auto* adapted = sp.enabled ? &sp.adapted : nullptr;
    const auto reference = mahoqc::posthf::make_spin_reference<R>(
        {ctx.problem, ctx.result, ctx.options, adapted, sp.enabled ? &sp.catalogue : nullptr},
        core);
    const auto densities = mahoqc::posthf::mp2_densities<R>(reference, ctx.problem);
    const auto orbitals = response::test::views(reference);
    const auto given = response::test::views(densities);
    const auto reduction =
        mahoqc::scf::reduce_overlap<R>(ctx.problem.overlap, ctx.options.overlap_eigenvalue);
    auto options = response::default_response_options<R>();
    options.compensated = sp.enabled;
    const R e = mahoqc::scalar_traits<R>::epsilon(), tau = options.threshold;
    const Index dropped = reduction.dropped.columns();
    const R condition =
        reduction.spectrum(reduction.spectrum.size() - 1) / reduction.spectrum(dropped);
    std::cerr << "run K " << ctx.problem.overlap.rows() << " dropped " << dropped << " cond "
              << text(condition) << " tau_R " << text(tau);
    try {
        const auto x = response::relaxed_densities<R>(orbitals, given, ctx.problem, reduction,
                                                      adapted, options);
        std::cerr << " steps " << x.response.iterations << " checks " << x.response.residual_checks
                  << " s_z " << text(x.response.residual) << " max|z| "
                  << text(x.response.largest_multiplier) << " r_F " << text(x.measured.coupling)
                  << " f-e " << text(x.measured.level_defect) << " E_rc-E_raw "
                  << text(x.energy_correction) << " flags " << x.response.negative_curvature
                  << x.response.near_singular;
        if (x.measured.species_relaxed)
            std::cerr << " species/(e cond) D "
                      << text(R(*x.measured.species_relaxed / (e * condition))) << " Omega "
                      << text(R(*x.measured.species_energy_weighted / (e * condition)));
    } catch (const mahoqc::Error& error) {
        std::cerr << " refused: " << error.what();
    }
    std::cerr << '\n';

    const auto solve = [&](const response::detail::Equation<R>& equation, const Vector& y,
                           const R& threshold, Index limit, const R& resolution) {
        return mahoqc::linalg::solve_symmetric<R>(
            {[&](auto v, auto image) { equation.apply(v, image); },
             [&](auto v, auto image) { equation.precondition(v, image); }},
            y, {threshold, limit, resolution});
    };
    const R tenth = response::detail::preconditioner_floor<R>();
    {
        Index pairs = 0, below_tenth = 0, below_three = 0;
        std::optional<R> least;
        for (const auto& s : orbitals.spins)
            for (Index i = 0; i < s.occupied; ++i)
                for (Index a = s.occupied; a < s.energies.size(); ++a) {
                    const R gap = s.energies(a) - s.energies(i), size = math::abs(gap);
                    least = least ? math::min(*least, gap) : gap;
                    ++pairs;
                    below_tenth += size < R(1) / R(10) ? 1 : 0;
                    below_three += size < R(3) / R(10) ? 1 : 0;
                }
        std::cerr << "gaps " << pairs << " smallest " << (least ? text(*least) : "none")
                  << " below 0.1 " << below_tenth << " below 0.3 " << below_three << '\n';
    }
    const R policy = orbitals.orbital_gradient / tenth;
    std::cerr << "floor";
    for (const auto& [numerator, denominator] :
         {std::pair{1, 100}, {3, 100}, {1, 10}, {3, 10}, {1, 1}}) {
        const response::detail::Equation<R> equation(orbitals, given, ctx.problem, sp.enabled,
                                                     R(R(numerator) / R(denominator)));
        const auto found = solve(equation, equation.right_hand_side(), tau, 1000, policy);
        std::cerr << "  " << numerator << '/' << denominator << ' ' << found.iterations << ' '
                  << name(found.outcome) << ' ' << text(found.residual);
    }
    std::cerr << '\n';
    const response::detail::Equation<R> equation(orbitals, given, ctx.problem, sp.enabled);
    const Vector& y = equation.right_hand_side();
    R threshold = tau;
    for (int power = 0; power <= 8; ++power) {
        std::cerr << "threshold tau/4^" << power << ' ' << text(threshold);
        for (const Index limit : {25, 50, 100, 200, 400}) {
            const auto found = solve(equation, y, threshold, limit, policy);
            std::cerr << "  " << limit << ": " << name(found.outcome) << ' ' << found.iterations
                      << ' ' << text(found.residual);
        }
        std::cerr << '\n';
        threshold /= R(4);
    }
    const Index n = equation.size();
    if (n == 0)
        return;
    mahoqc::linalg::Matrix<R> a(n, n);
    for (Index c = 0; c < n; ++c) {
        Vector unit(n), image(n);
        unit(c) = R(1);
        equation.apply(unit, image);
        for (Index r = 0; r < n; ++r)
            a(r, c) = image(r);
    }
    Vector values(n);
    mahoqc::linalg::symmetric_eigen(a, values);
    Index nearest = 0;
    R size(0);
    for (Index i = 0; i < n; ++i) {
        if (math::abs(values(i)) < math::abs(values(nearest)))
            nearest = i;
        size = math::max(size, R(math::abs(y(i))));
    }
    std::cerr << "flags unknowns " << n << " lowest " << text(values(0)) << " nearest "
              << text(values(nearest)) << " policy " << text(policy) << '\n';
    for (const auto& [label, along] :
         {std::pair{"y", Index(-1)}, {"y+lowest", Index(0)}, {"y+nearest", nearest}}) {
        Vector given_y(n);
        for (Index i = 0; i < n; ++i)
            given_y(i) = y(i) + (along < 0 ? R(0) : R(size * a(i, along)));
        std::cerr << "flags " << label;
        for (const int factor : {0, 1, 16, 256}) {
            // 0: resolution zero; otherwise the policy divided by 256, 16 and 1.
            const R resolution = factor == 0 ? R(0) : R(policy * R(factor) / R(256));
            const auto found = solve(equation, given_y, tau, 100, resolution);
            std::cerr << "  " << text(resolution) << ' ' << name(found.outcome) << ' '
                      << found.iterations << ' ' << found.negative_curvature << found.near_singular;
        }
        std::cerr << '\n';
    }
}

struct Measurement {
    static constexpr std::initializer_list<std::string_view> sections{"mp2"};
    template <mahoqc::RealScalar Real>
    Index before_scf(const io::Input<Real>& input, const mahoqc::scf::ScfOptions<Real>&,
                     io::OutputParts&, const mahoqc::system::Molecule<Real>&) const {
        const auto* controls = input.echo.find("mp2");
        const auto* core = controls ? controls->find("frozen_core") : nullptr;
        return core ? read_integer(*core, "mp2.frozen_core") : 0;
    }
    template <mahoqc::RealScalar Real>
    std::function<void(JsonValue&)> operator()(const ScfContext<Real>& ctx, Index core) const {
        measure(ctx, core);
        return {};
    }
};
} // namespace

int main(int argc, char** argv) { return scf_driver_main(argc, argv, Measurement{}); }

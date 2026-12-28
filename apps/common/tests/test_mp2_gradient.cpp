// Energy, densities, response and gradient of second order for a converged determinant, through
// the one function that runs them: what belongs together, the reference part and the limits bit for
// bit, molecules without a correlation part, turned frozen levels, moved, turned and renumbered
// molecules, and one component for each reference against differences of energies, RSP-EQ-020.
// Cases and limits: docs/verification/mp2-gradients.md, "Tests of the gradient" and "Energy
// differences".
#include "../mp2_gradient.hpp"

#include "contraction_budget.hpp"
#include "energy.hpp"
#include "gradient_molecule.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <limits>

// The calls of the eigensolver of binary64 are counted (linker option --wrap): those for an overlap
// matrix are the overlap reductions, whoever makes them.
#define EIGEN_BINARY64                                                                             \
    _ZN6mahoqc6linalg15symmetric_eigenENS0_15BasicMatrixViewIdEENS0_15BasicVectorViewIdEE
#define JOINED(a, b) a##b
#define NAME(a, b) JOINED(a, b)
extern "C" {
void NAME(__real_, EIGEN_BINARY64)(mahoqc::linalg::MatrixView<mahoqc::Binary64>,
                                   mahoqc::linalg::VectorView<mahoqc::Binary64>);
void NAME(__wrap_, EIGEN_BINARY64)(mahoqc::linalg::MatrixView<mahoqc::Binary64>,
                                   mahoqc::linalg::VectorView<mahoqc::Binary64>);
}
namespace {
const mahoqc::linalg::Matrix<mahoqc::Binary64>* watched = nullptr;
int reductions = 0;
} // namespace
void NAME(__wrap_, EIGEN_BINARY64)(mahoqc::linalg::MatrixView<mahoqc::Binary64> matrix,
                                   mahoqc::linalg::VectorView<mahoqc::Binary64> values) {
    bool overlap = watched != nullptr && matrix.rows() == watched->rows();
    for (mahoqc::Index q = 0; overlap && q < matrix.columns(); ++q)
        for (mahoqc::Index p = q; p < matrix.rows(); ++p)
            overlap = overlap && matrix(p, q) == (*watched)(p, q);
    reductions += overlap ? 1 : 0;
    NAME(__real_, EIGEN_BINARY64)(matrix, values);
}

// So are the conversions of a limit in posthf: one by the run itself, then one by the energy and
// one by the densities, each at its start.
#define MEMORY_BYTES _ZN6mahoqc6posthf6detail12memory_bytesEl
extern "C" {
mahoqc::Index NAME(__real_, MEMORY_BYTES)(mahoqc::Index);
mahoqc::Index NAME(__wrap_, MEMORY_BYTES)(mahoqc::Index);
}
namespace {
int limits_read = 0;
} // namespace
mahoqc::Index NAME(__wrap_, MEMORY_BYTES)(mahoqc::Index mib) {
    ++limits_read;
    return NAME(__real_, MEMORY_BYTES)(mib);
}

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::scf_gradient::test;
using linalg::Matrix;
using posthf::test::same_matrix;
using posthf::test::Shares;
using enum ErrorKind;
using enum scf::Method;
namespace rt = mahoqc::response_gradient::test;

template <class F>
void reject(F&& f, std::string_view text, ErrorKind kind, std::string_view location = "") {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location &&
                  std::string_view(e.what()).find(text) != std::string_view::npos,
              "wanted: " + std::string(text) + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + std::string(text));
}

template <RealScalar R> Mp2GradientPoint<R> view(const Point<R>& p) {
    return {p.gradient, p.options, p.reduction, p.adaptation(),
            p.catalogue ? &*p.catalogue : nullptr};
}
template <RealScalar R> Mp2GradientOptions<R> with(Index core, Index mib = 512) {
    Mp2GradientOptions<R> o;
    o.frozen_core = core;
    o.memory_mib = mib;
    return o;
}
// A few digits; the numbers of the wide types are too small for a narrow one.
template <RealScalar R> std::string text(const R& x) {
    const std::string all = format_decimal(x);
    const std::size_t exponent = all.find('e');
    return all.substr(0, std::min<std::size_t>(exponent, x < R(0) ? 6 : 5)) +
           (exponent == std::string::npos ? "" : all.substr(exponent));
}
template <RealScalar R> R largest(const Matrix<R>& a) {
    R m(0);
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            m = math::max(m, R(math::abs(a(p, q))));
    return m;
}

// What a run contracts, for the scales.
template <RealScalar R>
Given given_of(const Mp2GradientRun<R>& run, const posthf::SpinReference<R>& reference,
               const posthf::Mp2Densities<R>& t) {
    Given x;
    const bool closed = run.response.spin_summed;
    for (std::size_t s = 0; s < 2; ++s) {
        const std::size_t from = closed ? 0 : s;
        x.p[s] = table<R>(reference.spins[from].density);
        x.f[s] = table<R>(reference.spins[from].fock_ao);
        x.d[s] =
            scaled(table<R>(run.response.relaxed_ao[from]), closed ? Real64(1) / 2 : Real64(1));
    }
    x.omega_correlation = table<R>(run.response.energy_weighted_correlation);
    if (run.response.truncation_correlation)
        x.modes_correlation = table<R>(*run.response.truncation_correlation);
    x.amplitudes = amplitude_sizes(reference, t);
    return x;
}

// Every molecule with and without a core: the parts against the functions that make them, bit for
// bit, the sums of the forces, and limits.
template <RealScalar R>
void molecule(Shares<R>& shares, const Recipe& recipe, const Point<R>& p,
              const scf_gradient::detail::BlockSource<R>& source, Index core) {
    const std::string what = recipe.name +
                             (recipe.method == rhf   ? " RHF"
                              : recipe.method == uhf ? " UHF"
                                                     : " ROHF") +
                             ", core " + std::to_string(core);
    const auto run = mp2_gradient_run<R>(view(p), with<R>(core));
    check(same(run.gradient.reference, scf_gradient::hf_gradient<R>(p.gradient)),
          what + ": the reference part is not hf_gradient");
    const auto energy =
        posthf::mp2<R>({p.problem, p.result, p.options, p.adaptation(), nullptr}, {core, 512});
    check(run.energy.total == energy.total && run.energy.correlation == energy.correlation &&
              run.corrected_energy == R(energy.total + run.response.energy_correction) &&
              run.gradient.total.columns() == std::ssize(p.molecule.nuclei()),
          what + ": the energies that belong to the gradient");
    check(run.densities.amplitudes.empty() && run.densities.kept == posthf::KeptAmplitudes::none,
          what + ": the amplitudes are not released");

    // Singles without any double still give all terms but that of the amplitudes.
    const auto terms = terms_of(run.gradient);
    const bool doubles = largest(*terms[7]) > R(0);
    check(largest(*terms[5]) > R(0) && largest(*terms[6]) > R(0) && largest(*terms[8]) > R(0) &&
              (largest(*terms[9]) > R(0)) == !recipe.cutoff.empty() &&
              doubles == (run.energy.same_spin + run.energy.opposite_spin != R(0)),
          what + ": a correlation term without a contribution");

    const auto kept =
        posthf::mp2_densities<R>(run.reference, p.problem, {posthf::KeptAmplitudes::active, 512});
    const Terms scale =
        given_scales<R>(source, p.molecule, given_of(run, run.reference, kept), Modes(p.reduction));
    for (std::size_t t = 0; t < 10; ++t)
        for (Index d = 0; d < 3; ++d) {
            R force(0), bound(0);
            for (Index a = 0; a < run.gradient.total.columns(); ++a) {
                force += (*terms[t])(d, a);
                bound += scalar_traits<R>::epsilon() * convert<R>(scale[t](d, a));
            }
            shares.at_most("sum of the forces", force, bound, what + ", " + term_names[t]);
        }

    // The plan of all phases: each number from its own planner; the least limit is accepted and
    // one byte less refused with the phase that needs most.
    const auto ranges = shell_ranges(p.set, p.gradient.kind);
    const auto over = posthf::KeptAmplitudes::active;
    check(run.plan.densities == posthf::plan_mp2_densities(run.reference, over).peak_bytes &&
              run.plan.contraction ==
                  posthf::plan_pair_density<R>(run.reference, over, ranges).peak_bytes,
          what + ": the plan of the phases");
    // The energy calculates with exactly the number of its planner, in bytes, and not with less.
    const auto with_limit = [&](Index bytes) {
        posthf::detail::Payload payload{bytes};
        return posthf::detail::evaluate<R>(
            {p.problem, p.result, p.options, p.adaptation(), nullptr}, core, payload);
    };
    check((run.plan.energy == 0) == !doubles &&
              with_limit(run.plan.energy).total == run.energy.total,
          what + ": the plan of the energy");
    if (run.plan.energy > 0)
        reject([&] { (void)with_limit(run.plan.energy - 1); },
               "needs at least " + std::to_string(run.plan.energy) + " bytes", invalid_input,
               "mp2.memory_mib");
    const Index most = std::max({run.plan.energy, run.plan.densities, run.plan.contraction});
    require_memory(run.plan, most);
    if (most > 0)
        reject([&] { require_memory(run.plan, most - 1); },
               "phase needs at least " + std::to_string(most) + " bytes", invalid_input,
               "mp2.memory_mib");
    // An accepted limit changes no number of densities, response or gradient.
    for (const Index mib : {Index{1}, Index{4096}}) {
        const auto other = mp2_gradient_run<R>(view(p), with<R>(core, mib));
        const auto again = terms_of(other.gradient);
        for (std::size_t t = 0; t < 10; ++t)
            check(same_matrix(*terms[t], *again[t]), what + ": a term depends on the limit");
        check(same_matrix(run.gradient.total, other.gradient.total) &&
                  run.energy.total == other.energy.total &&
                  run.corrected_energy == other.corrected_energy &&
                  std::ranges::equal(run.densities.correction, other.densities.correction,
                                     same_matrix<R>) &&
                  std::ranges::equal(run.densities.theta, other.densities.theta, same_matrix<R>) &&
                  std::ranges::equal(run.response.relaxed_ao, other.response.relaxed_ao,
                                     same_matrix<R>) &&
                  same_matrix(run.response.energy_weighted, other.response.energy_weighted),
              what + ": a number depends on the limit");
    }
    std::cout << scalar_traits<R>::name << ' ' << what << ": largest component "
              << text(largest(run.gradient.total)) << ", E(2) " << text(run.energy.correlation)
              << ", E_rc-E_raw " << text(run.response.energy_correction) << ", net torque "
              << text(run.gradient.diagnostics.net_torque[0]) << '\n';
}

// The molecules of one reference, or of all if there is none.
using Only = std::optional<scf::Method>;
template <RealScalar R> void molecules(const Only& only) {
    Shares<R> shares;
    for (const Recipe& recipe : {water(), hydroxyl(uhf), amidogen(rohf), hydrogens(rhf),
                                 hydrogens(uhf), hydrogens(rohf)}) {
        if (only && *only != recipe.method)
            continue;
        const Point<R> p(recipe);
        const auto source =
            remembered(scf_gradient::detail::kernels<R>(p.molecule, p.set, p.gradient.kind));
        molecule<R>(shares, recipe, p, source, 0);
        // The cation of H4 as ROHF with a core has singles alone.
        if (recipe.cutoff.empty() || recipe.method == rohf)
            molecule<R>(shares, recipe, p, source, 1);
    }
    shares.print("molecules");
}

// Which phase a refusal names, and the order of the first errors.
template <RealScalar R> void limits() {
    const auto named = [](const Mp2GradientPlan& plan, const char* phase) {
        reject([&] { require_memory(plan, 9); },
               std::string("MP2 ") + phase + " phase needs at least 10 bytes", invalid_input,
               "mp2.memory_mib");
        require_memory(plan, 10);
    };
    named({10, 1, 2}, "energy");
    named({1, 10, 2}, "densities");
    named({1, 2, 10}, "contraction");
    named({10, 10, 10}, "energy");
    named({9, 10, 10}, "densities");
    require_memory({}, 0);

    const Point<R> p(water());
    const auto run = [&](Index core, Index mib) {
        return [&, core, mib] { (void)mp2_gradient_run<R>(view(p), with<R>(core, mib)); };
    };
    reject(run(-1, 0), "memory limit out of range", invalid_input, "mp2.memory_mib");
    reject(run(-1, std::numeric_limits<Index>::max()), "memory limit out of range", invalid_input,
           "mp2.memory_mib");
    reject(run(-1, 1), "frozen count", invalid_input, "mp2.frozen_core");
    reject(run(6, 1), "frozen count", invalid_input, "mp2.frozen_core");
    // The response with its own limits, after the energy.
    auto options = with<R>(0);
    options.response_iterations = 0;
    reject([&] { (void)mp2_gradient_run<R>(view(p), options); }, "Orbital response",
           internal_error);
    options.response_iterations = 1;
    options.response_threshold = scalar_traits<R>::epsilon();
    reject([&] { (void)mp2_gradient_run<R>(view(p), options); }, "did not converge", not_converged);
    // Two methods for one determinant.
    auto other = p.options;
    other.method = uhf;
    reject(
        [&] {
            (void)mp2_gradient_run<R>(
                Mp2GradientPoint<R>{p.gradient, other, p.reduction, nullptr, nullptr});
        },
        "two methods", internal_error);
}

// A reference for the planner of the energy that does not fit together, or not to the determinant,
// is refused before anything is read by its numbers.
template <RealScalar R> void planner_inputs() {
    const Point<R> oh(hydroxyl(uhf)), closed(water());
    const auto refuse = [](const Point<R>& p, auto&& change) {
        const posthf::Mp2Reference<R> determinant{p.problem, p.result, p.options, nullptr, nullptr};
        auto spins = posthf::make_spin_reference<R>(determinant, 0);
        check(posthf::plan_mp2_energy<R>(determinant, spins) > 0, "the plan of the energy");
        change(spins);
        reject([&] { (void)posthf::plan_mp2_energy<R>(determinant, spins); }, "Inconsistent",
               internal_error);
    };
    for (const Point<R>* p : {&oh, &closed}) {
        refuse(*p, [](auto& x) { x = {}; });
        refuse(*p, [](auto& x) { x.spins.clear(); });
        refuse(*p, [](auto& x) { x.spins.pop_back(); });
        refuse(*p, [](auto& x) { x.spins.emplace_back(); });
        refuse(*p, [](auto& x) { x.spin_summed = !x.spin_summed; });
        refuse(*p, [](auto& x) { x.method = rohf; });
        refuse(*p, [](auto& x) { x.spins.back().occupied = 1000; });
        refuse(*p, [](auto& x) { x.spins.back().occupied = -1; });
        refuse(*p, [](auto& x) { x.spins.back().frozen = {-1}; });
        refuse(*p, [](auto& x) { x.spins.back().active.back() = 1000; });
        refuse(*p, [](auto& x) { x.spins.back().coefficients = Matrix<R>(2, 2); });
        refuse(*p, [](auto& x) { x.spins.back().labels.resize(1); });
    }
    // Whole, but of another determinant.
    refuse(closed, [&](auto& x) {
        x = posthf::make_spin_reference<R>({oh.problem, oh.result, oh.options, nullptr, nullptr});
    });
    refuse(oh, [&](auto& x) { std::swap(x.spins[0], x.spins[1]); });
    // The orbitals of one spin twice.
    for (const std::size_t twice : {0U, 1U})
        refuse(oh, [&](auto& x) {
            x.spins[1 - twice] =
                std::move(posthf::make_spin_reference<R>(
                              {oh.problem, oh.result, oh.options, nullptr, nullptr})
                              .spins[twice]);
        });
}

// The reduction is that of the SCF: other eigenvalues, dropped or retained, are refused, and a
// difference like that of two runs of an eigensolver is not.
template <RealScalar R> void other_reduction() {
    Point<R> p(hydrogens(rhf));
    const auto run = [&] { (void)mp2_gradient_run<R>(view(p), with<R>(0)); };
    const auto compare = [&] { require_same_overlap(p.result, p.reduction); };
    const R e = scalar_traits<R>::epsilon();
    for (const Index i : {Index{0}, Index{1}, Index{3}}) {
        R& s = p.reduction.spectrum(i);
        const R kept = s;
        s = kept + e;
        compare();
        for (const R& other : {R(kept / R(2)), R(kept * R(2))}) {
            s = other;
            reject(compare, "another overlap reduction", internal_error);
        }
        s = scalar_traits<R>::largest() * R(2);
        compare(); // the response refuses it
        if (i == 3)
            reject(run, "nonfinite overlap eigenvalue", numerical_failure);
        s = kept;
    }
    linalg::Vector<R> fewer(3); // the same as far as they go
    for (Index i = 0; i < 3; ++i)
        fewer(i) = p.reduction.spectrum(i);
    p.reduction.spectrum = std::move(fewer);
    reject(run, "another overlap reduction", internal_error);
    p.reduction = scf::reduce_overlap<R>(p.problem.overlap, R(R(1) / R(10000)));
    check(p.reduction.dropped.columns() == 0, "a reduction of full rank");
    reject(run, "another overlap reduction", internal_error);
}

// Densities of another number of spins do not reach the contraction.
void other_spins() {
    const Point<Binary64> p(water());
    auto run = mp2_gradient_run<Binary64>(view(p), with<Binary64>(0));
    const auto contract = [&] {
        (void)contract_mp2(view(p), run.reference, run.densities, run.response, 1);
    };
    run.response.spin_summed = false;
    reject(contract, "relaxed densities of other spins", internal_error);
    run.response.relaxed_ao.clear();
    reject(contract, "relaxed densities of other spins", internal_error);
    run.densities.theta.clear();
    reject([&] { (void)response_view(run.densities); }, "densities of other spins", internal_error);
}

// One reduction of the overlap for the response and the gradient, that of the point.
void one_reduction() {
    for (const Recipe& recipe : {water(), hydrogens(rohf)}) {
        const Point<Binary64> p(recipe);
        watched = &p.data.one_electron.overlap;
        reductions = 0;
        (void)mp2_gradient_run<Binary64>(view(p));
        check(reductions == 0, recipe.name + ": a second overlap reduction");
        // The counter sees one where one is made.
        (void)scf_gradient::hf_gradient<Binary64>(p.gradient);
        check(reductions == 1, recipe.name + ": the counter of the reductions");
        watched = nullptr;
    }
}

// A contraction that needs more than one MiB is refused before the energy is calculated.
void plan_first() {
    const Recipe helium{"He",
                        {"He"},
                        {{"0", "0", "0"}},
                        {{0, 0, {"1.2"}, {"1"}}, {0, 4, {"0.9"}, {"1"}}, {0, 4, {"0.4"}, {"1"}}},
                        rhf,
                        0,
                        0,
                        basis::FunctionKind::cartesian};
    const Point<Binary64> p(helium);
    limits_read = 0;
    reject([&] { (void)mp2_gradient_run<Binary64>(view(p), with<Binary64>(0, 1)); },
           "MP2 contraction phase needs at least", invalid_input, "mp2.memory_mib");
    check(limits_read == 1, "the energy before the plan of all phases");
    (void)posthf::mp2<Binary64>({p.problem, p.result, p.options, nullptr, nullptr}, {0, 1});
    check(limits_read == 2, "the counter of the limits");
}

// The residual of the response reaches the gate of the torque of the total. The density is spoiled,
// so that there is a torque.
template <RealScalar R> void residual_handed_on() {
    const Point<R> p(water());
    auto run = mp2_gradient_run<R>(view(p), with<R>(0));
    const auto mp2 =
        posthf::mp2_densities<R>(run.reference, p.problem, {posthf::KeptAmplitudes::active, 512});
    Matrix<R>& density = run.response.relaxed_ao.front();
    for (Index q = 0; q < density.columns(); ++q)
        for (Index m = 0; m < density.rows(); ++m)
            density(m, q) += R(1) / R(4);
    const auto warned = [&](const R& residual) {
        run.response.response.residual = residual;
        const auto got = contract_mp2(view(p), run.reference, mp2, run.response,
                                      std::numeric_limits<Index>::max());
        return std::ranges::any_of(got.warnings, [](const std::string& t) {
            return t.find("net torque") != std::string::npos;
        });
    };
    check(warned(R(0)) && !warned(R(100)), "the residual of the response is not handed on");
}

Recipe beryllium(scf::Method method) {
    const std::vector<std::string> e{"Be", "H"};
    return {"BeH", e, {{"0", "0.125", "0"}, {"0.25", "0", "2.5"}}, small_shells(e), method, 0, 1};
}

// All electrons frozen, no virtual orbital, and one spin without active orbitals.
template <RealScalar R> void without() {
    Recipe helium{
        "He", {"He"}, {{"0.5", "-0.25", "0.125"}}, {{0, 0, {"6.4", "1.2"}, {"0.3", "0.8"}}}};
    for (const auto& [recipe, core] :
         {std::pair{water(), Index{5}}, std::pair{helium, Index{0}},
          std::pair{beryllium(uhf), Index{2}}, std::pair{beryllium(rohf), Index{2}}}) {
        const Point<R> p(recipe);
        const auto run = mp2_gradient_run<R>(view(p), with<R>(core));
        const auto terms = terms_of(run.gradient);
        const bool closed = recipe.method == rhf;
        // Of BeH one electron of alpha is active and none of beta: no double, but singles for ROHF.
        const bool singles = recipe.method == rohf;
        check(largest(*terms[7]) == R(0) && run.energy.same_spin == R(0) &&
                  run.energy.opposite_spin == R(0),
              recipe.name + ": amplitudes without a double");
        if (singles) {
            check(largest(*terms[5]) > R(0) && largest(*terms[8]) > R(0),
                  recipe.name + ": the singles have no density");
            continue;
        }
        for (std::size_t t = 5; t < 10; ++t)
            check(largest(*terms[t]) == R(0), recipe.name + ": a correlation term is not zero");
        for (Index a = 0; a < run.gradient.total.columns(); ++a)
            for (Index d = 0; d < 3; ++d)
                check(run.gradient.total(d, a) == run.gradient.reference.total(d, a),
                      recipe.name + ": the total is not that of the reference");
        check(run.corrected_energy == p.result.total &&
                  run.gradient.warnings.empty() == run.gradient.reference.warnings.empty(),
              recipe.name + ": energy without correlation");
        if (closed && core == 5)
            check(run.plan.energy == 0 && run.plan.densities == 0 && run.plan.contraction == 0,
                  recipe.name + ": a plan without work");
    }
}

// contract_mp2 for a closed shell with blocks that are already known.
template <RealScalar R>
scf_gradient::CorrelatedGradient<R>
contracted(const Point<R>& p, const scf_gradient::detail::BlockSource<R>& source,
           const posthf::SpinReference<R>& ref, const posthf::Mp2Densities<R>& mp2,
           const response_gradient::RelaxedDensities<R>& response) {
    namespace seam = scf_gradient::detail;
    seam::SpinDensities<R> densities{ref.spins[0].density.clone(), ref.spins[0].density.clone()};
    const auto fock = scf::spin_fock<R>(p.problem, rhf, densities.alpha, densities.beta, true);
    Matrix<R> half = response.relaxed_ao[0].clone();
    for (Index q = 0; q < half.columns(); ++q)
        for (Index m = 0; m < half.rows(); ++m)
            half(m, q) /= R(2);
    posthf::PairDensity<R> pairs(ref, mp2, shell_ranges(p.set, p.gradient.kind),
                                 std::numeric_limits<Index>::max());
    const scf_gradient::PairStream<R> stream{
        source.sizes, [&](Index m) { pairs.begin(m); },
        [&](Index n, std::span<R> block) { pairs.fill(n, block); }};
    const scf_gradient::CorrelationWeights<R> weights{
        half, half,   response.energy_weighted_correlation, std::nullopt, &p.reduction,
        R(0), &stream};
    const seam::Determinant<R> determinant{p.molecule, p.result.density, densities,
                                           fock,       p.reduction,      p.gradient.kind,
                                           R(0),       nullptr,          false};
    return seam::contract<R>(determinant, source,
                             seam::overlap_gap<R>(p.reduction, p.gradient.kind), &weights);
}

// A core around a whole level of two equal orbitals, which are turned inside; the fixture has no
// such model. MgH+ on a line without symmetry data: the pi orbitals of the 2p level are equal up
// to rounding and frozen together with all below them.
template <RealScalar R> void frozen_level() {
    Shares<R> shares;
    const Recipe recipe{"MgH+",
                        {"Mg", "H"},
                        {{"0", "0", "0"}, {"0", "0", "3.25"}},
                        {{0, 0, {"60"}, {"1"}},
                         {0, 0, {"6"}, {"1"}},
                         {0, 0, {"0.12"}, {"1"}},
                         {0, 1, {"4"}, {"1"}},
                         {0, 1, {"0.2"}, {"1"}},
                         {1, 0, {"0.45"}, {"1"}}},
                        rhf,
                        1};
    const Point<R> p(recipe);
    const auto& levels = p.result.orbital_energies;
    constexpr Index core = 5;
    const auto apart_by = [&](Index i) -> R { return math::abs(R(levels(i + 1) - levels(i))); };
    Index x = 0;
    for (Index i = 1; i + 1 < core; ++i)
        if (apart_by(i) < apart_by(x))
            x = i;
    const Index y = x + 1;
    check(apart_by(x) < math::sqrt(scalar_traits<R>::epsilon()) &&
              apart_by(core - 1) > R(1) / R(2) && p.problem.n_alpha == core + 1,
          "MgH+: no frozen level of two orbitals, " + text(apart_by(x)) + ", gap " +
              text(apart_by(core - 1)));
    const auto source =
        remembered(scf_gradient::detail::kernels<R>(p.molecule, p.set, p.gradient.kind));
    const auto again = [&](const posthf::SpinReference<R>& ref) {
        Mp2GradientRun<R> out;
        auto mp2 = posthf::mp2_densities<R>(ref, p.problem, {posthf::KeptAmplitudes::active, 512});
        out.response = response_gradient::relaxed_densities<R>(
            response_view(ref), response_view(mp2), p.problem, p.reduction, nullptr,
            response_gradient::default_response_options<R>());
        out.gradient = contracted(p, source, ref, mp2, out.response);
        return std::pair{std::move(out), std::move(mp2)};
    };
    auto turned =
        posthf::make_spin_reference<R>({p.problem, p.result, p.options, nullptr, nullptr}, core);
    const auto [first, first_mp2] = again(turned);
    // The budgets for given matrices and amplitudes of both runs, without the errors of what is
    // computed: with these a budget is 10^10 times as wide here and shows nothing.
    const Modes modes(p.reduction);
    const auto limits =
        given_scales<R>(source, p.molecule, given_of(first, turned, first_mp2), modes);
    auto& set = turned.spins[0];
    const Index n = set.energies.size();
    const R cosine = R(3) / R(5), sine = R(4) / R(5);
    const auto turn = [&](R& u, R& v) {
        const R one = cosine * u + sine * v, two = cosine * v - sine * u;
        u = one;
        v = two;
    };
    for (Index m = 0; m < p.problem.overlap.rows(); ++m)
        turn(set.coefficients(m, x), set.coefficients(m, y));
    for (Index q = 0; q < n; ++q)
        turn(set.fock(q, x), set.fock(q, y));
    for (Index q = 0; q < n; ++q)
        turn(set.fock(x, q), set.fock(y, q));
    const auto [second, second_mp2] = again(turned);
    const auto other =
        given_scales<R>(source, p.molecule, given_of(second, turned, second_mp2), modes);
    // The orbitals of the level take part in the relaxed density, and the turn changes their rows.
    R part(0), changed(0);
    for (Index q = 0; q < n; ++q) {
        const R &u = first.response.relaxed[0](x, q), &v = second.response.relaxed[0](x, q);
        part = math::max(part, R(math::abs(u)));
        changed = math::max(changed, R(math::abs(R(u - v))));
    }
    check(part > R(1) / R(10000) && changed > part / R(10), "MgH+: the frozen level takes no part");
    const auto s = terms_of(first.gradient), t = terms_of(second.gradient);
    R worst(0);
    for (std::size_t i = 0; i < 10; ++i)
        for (Index a = 0; a < 2; ++a)
            for (Index d = 0; d < 3; ++d) {
                worst = math::max(worst, R(math::abs(R((*s[i])(d, a) - (*t[i])(d, a)))));
                shares.at_most(std::string("frozen level turned, ") + term_names[i],
                               R((*s[i])(d, a) - (*t[i])(d, a)),
                               R(scalar_traits<R>::epsilon() *
                                 (convert<R>(limits[i](d, a)) + convert<R>(other[i](d, a)))),
                               "MgH+");
            }
    std::cout << scalar_traits<R>::name << " MgH+, frozen level turned: apart by " << text(worst)
              << ", largest correlation term " << text(largest(*s[6]))
              << ", rows of the level in D " << text(part) << '\n';
    shares.print("MgH+");
}

// ---- other positions of one molecule --------------------------------------------------------

// The molecule shifted, turned, and with nuclei and shells in another order; each with an SCF of
// its own. `limit` as in the table of the budgets.
template <RealScalar R> void invariance(bool tight, const R& limit, const Only& only) {
    for (const Recipe& recipe : {water(), hydroxyl(uhf), amidogen(rohf)}) {
        if (only && *only != recipe.method)
            continue;
        const auto where = positions<R>(recipe);
        const Point<R> p(recipe, where, false, tight);
        auto options = with<R>(1);
        if (tight)
            options.response_threshold = p.options.orbital_gradient;
        const auto want = mp2_gradient_run<R>(view(p), options);
        const auto compare = [&](const Point<R>& other, const char* what, auto&& image) {
            const auto got = mp2_gradient_run<R>(view(other), options);
            R worst = math::abs(R(got.corrected_energy - want.corrected_energy));
            for (Index a = 0; a < want.gradient.total.columns(); ++a) {
                const std::array<R, 3> expected = image(want.gradient.total, a);
                const Index atom =
                    other.molecule.nuclei()[0].atomic_number == p.molecule.nuclei()[0].atomic_number
                        ? a
                        : (a + 1) % want.gradient.total.columns();
                for (Index d = 0; d < 3; ++d)
                    worst = math::max(
                        worst, R(math::abs(R(got.gradient.total(d, atom) - expected[at(d)]))));
            }
            std::cout << scalar_traits<R>::name << ' ' << recipe.name << ", " << what
                      << ": apart by " << text(worst) << '\n';
            check(worst <= limit, recipe.name + ", " + what + ": another gradient");
        };
        const auto as_it_is = [](const Matrix<R>& g, Index a) {
            return std::array<R, 3>{g(0, a), g(1, a), g(2, a)};
        };
        auto shifted = where, turned = where;
        const std::array<std::array<int, 3>, 3> q{{{2, -1, 2}, {2, 2, -1}, {-1, 2, 2}}}; // over 3
        const auto rotate = [&](const std::array<R, 3>& v) {
            std::array<R, 3> out{};
            for (std::size_t r = 0; r < 3; ++r) {
                R sum(0);
                for (std::size_t c = 0; c < 3; ++c)
                    sum += R(q[r][c]) * v[c];
                out[r] = sum / R(3);
            }
            return out;
        };
        for (std::size_t a = 0; a < where.size(); ++a) {
            shifted[a][0] += R(3) / R(4);
            shifted[a][1] -= R(5) / R(8);
            shifted[a][2] += R(1) / R(2);
            turned[a] = rotate(where[a]);
        }
        compare(Point<R>(recipe, shifted, false, tight), "shifted", as_it_is);
        compare(Point<R>(recipe, turned, false, tight), "turned",
                [&](const Matrix<R>& g, Index a) { return rotate(as_it_is(g, a)); });
        // The last nucleus first, and the shells of each nucleus in the opposite order.
        Recipe renumbered = recipe;
        const Index atoms = std::ssize(recipe.elements);
        std::ranges::rotate(renumbered.elements, renumbered.elements.end() - 1);
        auto moved = where;
        std::ranges::rotate(moved, moved.end() - 1);
        for (ShellText& s : renumbered.shells)
            s.atom = (s.atom + 1) % atoms;
        std::ranges::reverse(renumbered.shells);
        std::ranges::stable_sort(renumbered.shells, {}, &ShellText::atom);
        compare(Point<R>(renumbered, moved, false, tight), "renumbered", as_it_is);
    }
}

// The same determinant with its point group: species, compensated sums, the covariance gate.
template <RealScalar R> void symmetry_on() {
    Recipe r = water();
    r.positions = {{"0", "0", "0.125"}, {"0", "1.4375", "-0.875"}, {"0", "-1.4375", "-0.875"}};
    Recipe open = amidogen(rohf);
    open.positions = {{"0", "0", "0.125"}, {"0", "1.5", "-1.125"}, {"0", "-1.5", "-1.125"}};
    for (const Recipe& recipe : {r, open}) {
        const Point<R> on(recipe, positions<R>(recipe), true);
        Positions<R> projected;
        for (const auto& nucleus : on.molecule.nuclei())
            projected.push_back(nucleus.position);
        const Point<R> off(recipe, projected);
        const auto a = mp2_gradient_run<R>(view(on), with<R>(1)),
                   b = mp2_gradient_run<R>(view(off), with<R>(1));
        const auto& x = a.gradient.diagnostics;
        check(x.symmetry_defect && *x.symmetry_defect <= x.symmetry_gate &&
                  same(a.gradient.reference, scf_gradient::hf_gradient<R>(on.gradient)),
              recipe.name + ": symmetry");
        // The response sums its Fock builds with compensation, as the SCF with symmetry.
        const auto direct = [&](bool compensated) {
            const auto options = with<R>(1);
            return response_gradient::relaxed_densities<R>(
                response_view(a.reference), response_view(a.densities), on.problem, on.reduction,
                on.adaptation(),
                {options.response_threshold, options.response_iterations, compensated});
        };
        const auto equal = [&](const response_gradient::RelaxedDensities<R>& other) {
            return std::ranges::equal(a.response.relaxed_ao, other.relaxed_ao, same_matrix<R>) &&
                   same_matrix(a.response.energy_weighted, other.energy_weighted);
        };
        check(equal(direct(true)) && !equal(direct(false)),
              recipe.name + ": compensated sums of the response");
        R worst(0);
        for (Index n = 0; n < 3; ++n)
            for (Index d = 0; d < 3; ++d)
                worst = math::max(worst,
                                  R(math::abs(R(a.gradient.total(d, n) - b.gradient.total(d, n)))));
        std::cout << scalar_traits<R>::name << ' ' << recipe.name
                  << ", symmetry on and off: apart by " << text(worst) << ", defect "
                  << text(*x.symmetry_defect) << " gate " << text(x.symmetry_gate) << '\n';
        if (scalar_traits<R>::precision() >= 53)
            check(worst <= parse_decimal<R>("1e-8"), recipe.name + ": symmetry on and off");
    }
}

// ---- differences of energies ----------------------------------------------------------------

// The energies of a point: the calls of mp2_gradient_run without the contraction, whose derivative
// integrals would take most of the time.
template <RealScalar R>
Mp2GradientRun<R> energies_of(const Point<R>& p, const Mp2GradientOptions<R>& options) {
    const posthf::Mp2Reference<R> determinant{p.problem, p.result, p.options, nullptr, nullptr};
    Mp2GradientRun<R> x;
    x.reference = posthf::make_spin_reference<R>(determinant, options.frozen_core);
    x.energy = posthf::mp2<R>(determinant, {options.frozen_core, options.memory_mib});
    x.densities = posthf::mp2_densities<R>(x.reference, p.problem);
    x.response = response_gradient::relaxed_densities<R>(
        response_view(x.reference), response_view(x.densities), p.problem, p.reduction, nullptr,
        {options.response_threshold, options.response_iterations, false});
    x.corrected_energy = x.energy.total + x.response.energy_correction;
    return x;
}

// An upper bound for the square of the largest sine of the angles between the spaces of the columns
// of a and of b, all in the metric s of the center, in which a is orthonormal: b is normalized in
// that of its own point and need not be so here. With r = b - a (a^T s b) and g = b^T s b it is
// tr(r^T s r) over the smallest eigenvalue of g, which is at least 1 - |g - 1|.
template <RealScalar R>
R sine_squared(const Matrix<R>& a, const Matrix<R>& b, linalg::ConstMatrixView<R> s) {
    using enum linalg::Transpose;
    const auto times = [](linalg::ConstMatrixView<R> x, linalg::ConstMatrixView<R> y, bool turned) {
        Matrix<R> out(turned ? x.columns() : x.rows(), y.columns());
        linalg::multiply(turned ? transpose : none, none, R(1), x, y, R(0), out);
        return out;
    };
    const auto defect = [&](const Matrix<R>& x) -> R { // of its orthonormality
        const Matrix<R> sx = times(s, x, false), g = times(x, sx, true);
        R sum(0);
        for (Index q = 0; q < g.columns(); ++q)
            for (Index p = 0; p < g.rows(); ++p) {
                const R d = g(p, q) - R(p == q ? 1 : 0);
                sum += d * d;
            }
        return math::sqrt(sum);
    };
    check(a.columns() == b.columns(), "spaces of different dimensions");
    const R own = defect(b);
    check(defect(a) < parse_decimal<R>("1e-100") && own < R(1) / R(2),
          "orbitals that are not orthonormal in the metric of the center");
    const Matrix<R> sb = times(s, b, false), part = times(a, sb, true);
    Matrix<R> r = b.clone();
    linalg::multiply(none, none, R(-1), a, part, R(1), r);
    const Matrix<R> sr = times(s, r, false);
    R size(0);
    for (Index q = 0; q < r.columns(); ++q)
        for (Index p = 0; p < r.rows(); ++p)
            size += r(p, q) * sr(p, q);
    return size / (R(1) - own);
}

// One component against the fourth-order difference with h = 2^-40 and 2^-41 bohr, for E_raw and
// for E_rc apart.
template <RealScalar R>
void differences(const Recipe& recipe, Index core, std::size_t atom, std::size_t direction) {
    const auto where = positions<R>(recipe);
    const Point<R> center(recipe, where, false, true);
    auto options = with<R>(core);
    options.response_threshold = center.options.orbital_gradient;
    const auto run = mp2_gradient_run<R>(view(center), options);
    const auto same = energies_of(center, options);
    check(same.energy.total == run.energy.total && same.corrected_energy == run.corrected_energy,
          recipe.name + ": other energies than those of the run");
    const R half = math::integer_power(R(2), Index(-41)), floor = parse_decimal<R>("1e-100");
    R correction = math::abs(run.response.energy_correction), size = math::abs(run.energy.total),
      condition = run.response.measured.coupling, residual = run.response.response.residual;
    // The torque of the center: no mode is dropped and the functions are solid harmonics.
    check(run.gradient.diagnostics.torque_rule && center.reduction.dropped.columns() == 0,
          recipe.name + ": no rule for the torque");
    R torque(0);
    for (const R& t : run.gradient.diagnostics.net_torque) {
        check(math::abs(t) <= floor, recipe.name + ": net torque " + text(t));
        torque = math::max(torque, R(math::abs(t)));
    }
    // The square of the largest sine between the occupied spaces of a point and of the center.
    R angle(0);
    std::array<std::array<R, 2>, 9> energies{}; // at -4 .. 4 times h/2
    for (const int step : {-4, -2, -1, 1, 2, 4}) {
        auto moved = where;
        moved[atom][direction] += R(step) * half;
        const Point<R> p(recipe, moved, false, true);
        const auto x = energies_of(p, options);
        energies[static_cast<std::size_t>(step + 4)] = {x.energy.total, x.corrected_energy};
        correction = math::max(correction, R(math::abs(x.response.energy_correction)));
        size = math::max(size, R(math::abs(x.energy.total)));
        condition = math::max(condition, x.response.measured.coupling);
        residual = math::max(residual, x.response.response.residual);
        check(p.reduction.dropped.columns() == center.reduction.dropped.columns(),
              recipe.name + ": another retained space");
        R apart(0);
        for (std::size_t s = 0; s < run.reference.spins.size(); ++s) {
            const auto &a = run.reference.spins[s], &b = x.reference.spins[s];
            check(a.frozen == b.frozen, recipe.name + ": another frozen set");
            const auto columns = [](const auto& set, const std::vector<Index>& list) {
                Matrix<R> c(set.coefficients.rows(), std::ssize(list));
                for (Index q = 0; q < c.columns(); ++q)
                    for (Index m = 0; m < c.rows(); ++m)
                        c(m, q) = set.coefficients(m, list[at(q)]);
                return c;
            };
            for (const bool frozen : {true, false}) {
                const R sine = sine_squared<R>(columns(a, frozen ? a.frozen : a.active),
                                               columns(b, frozen ? b.frozen : b.active),
                                               center.data.one_electron.overlap);
                check(sine < math::integer_power(R(2), Index(-30)),
                      recipe.name + ": another occupied space, sine^2 " + text(sine));
                apart = math::max(apart, sine);
            }
        }
        std::cout << "  at " << step << " h/2: retained " << p.reduction.retained.columns()
                  << ", frozen " << x.reference.spins[0].frozen.size() << ", r_F "
                  << text(x.response.measured.coupling) << " s_z "
                  << text(x.response.response.residual) << ", sine^2 of the occupied spaces "
                  << text(apart) << '\n';
        angle = math::max(angle, apart);
    }
    const auto difference = [&](std::size_t kind, int width) -> R {
        const auto at_step = [&](int s) -> const R& {
            return energies[static_cast<std::size_t>(s + 4)][kind];
        };
        return (R(8) * (at_step(width) - at_step(-width)) -
                (at_step(2 * width) - at_step(-2 * width))) /
               (R(12 * width) * half);
    };
    // The noise of the formula: errors of the energies times 3/2, over h/2.
    const R e = scalar_traits<R>::epsilon();
    const R k = math::from_integer<R>(center.problem.overlap.rows());
    const R from_residual = R(3) / R(2) * correction / half,
            from_rounding = R(3) / R(2) * R(64) * k * e * size / half;
    const R analytic = run.gradient.total(static_cast<Index>(direction), static_cast<Index>(atom));
    std::cout << recipe.name << ", core " << core << ", nucleus " << atom << " direction "
              << direction << ": " << text(analytic) << " hartree/bohr, correlation part "
              << text(R(analytic - run.gradient.reference.total(static_cast<Index>(direction),
                                                                static_cast<Index>(atom))))
              << "; r_F " << text(condition) << " s_z " << text(residual) << " noise "
              << text(from_residual) << " and " << text(from_rounding) << "; sine^2 of the spaces "
              << text(angle) << ", net torque " << text(torque) << '\n';
    check(from_residual < floor && from_rounding < floor,
          recipe.name + ": no result, too much noise");
    std::array<R, 2> slopes{};
    for (std::size_t kind = 0; kind < 2; ++kind) {
        const R wide = difference(kind, 2), narrow = difference(kind, 1);
        slopes[kind] = narrow;
        const R limit = R(2) * math::abs(R(wide - narrow)) + floor,
                error = math::abs(R(analytic - narrow));
        std::cout << "  " << (kind == 0 ? "E_raw" : "E_rc") << ": error " << text(error)
                  << " limit " << text(limit) << '\n';
        check(error <= limit, recipe.name + ": the gradient is not the slope of the energy");
    }
    std::cout << "  slopes apart by " << text(R(math::abs(R(slopes[0] - slopes[1])))) << '\n';
}

} // namespace

// Usage: test_mp2_gradient molecules[:rhf|:uhf|:rohf]|limits|frozen|symmetry TYPE
//        TYPE: binary (all of them), binary32, binary64, binary128, 256, 512
//        test_mp2_gradient invariance[:rhf|:uhf|:rohf] binary|512
//        test_mp2_gradient difference-water|difference-oh|difference-nh2 512
int main(int argc, char** argv) {
    try {
        check(argc == 3, "wrong arguments");
        // The two longest modes take a reference behind a colon.
        const std::string given = argv[1];
        const std::size_t colon = given.find(':');
        const std::string mode = given.substr(0, colon),
                          reference = colon == std::string::npos ? "" : given.substr(colon + 1);
        const std::string_view type = argv[2];
        check(reference.empty() || reference == "rhf" || reference == "uhf" || reference == "rohf",
              "wrong arguments");
        const Only only = reference.empty()    ? std::nullopt
                          : reference == "rhf" ? Only{rhf}
                          : reference == "uhf" ? Only{uhf}
                                               : Only{rohf};
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const auto run = [&]<RealScalar R>(std::type_identity<R>) {
            if (mode == "molecules") {
                molecules<R>(only);
                return;
            }
            if (mode == "limits") {
                limits<R>();
                planner_inputs<R>();
                other_reduction<R>();
                residual_handed_on<R>();
                without<R>();
                return;
            }
            if (mode == "frozen") {
                frozen_level<R>();
                return;
            }
            check(mode == "symmetry", "wrong arguments");
            symmetry_on<R>();
        };
        if (type.starts_with("binary")) { // one of them, or all
            const auto wanted = [&](std::string_view name) {
                return type == "binary" || type == name;
            };
            if (mode == "invariance") {
                invariance<Binary64>(false, parse_decimal<Binary64>("1e-8"), only);
                return 0;
            }
            if (mode == "limits") {
                one_reduction();
                other_spins();
                plan_first();
            }
            if (wanted("binary32"))
                run(std::type_identity<Binary32>{});
            if (wanted("binary64"))
                run(std::type_identity<Binary64>{});
#if defined(MAHOQC_ENABLE_BINARY128)
            if (wanted("binary128"))
                run(std::type_identity<Binary128>{});
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        using R = std::type_identity_t<MultiPrecision>;
        if (mode == "invariance")
            invariance<R>(true, parse_decimal<R>("1e-100"), only);
        else if (mode == "difference-water")
            differences<R>(water(), 1, 1, 2);
        else if (mode == "difference-oh")
            differences<R>(hydroxyl(uhf), 1, 1, 0);
        else if (mode == "difference-nh2")
            differences<R>(amidogen(rohf), 1, 0, 1);
        else
            run(std::type_identity<R>{});
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

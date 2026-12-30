// Energy, densities, response, gradient and density matrices of second order for a converged
// determinant, through the one function that runs them: what belongs together, the reference part
// and the limits bit for bit, molecules without a correlation part, turned frozen levels, moved,
// turned and renumbered molecules, and one component for each reference against differences of
// energies, RSP-EQ-020. Cases and limits: docs/verification/mp2-gradients.md, "Tests of the
// gradient" and "Energy differences".
#include "density_matrix_model.hpp"
#include "energy.hpp"
#include "mp2_gradient_points.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <cfenv>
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

// And the references of binary64: one for each run.
// Clang names a constrained template in its own way since version 18.
#if defined(__clang__) && __clang_major__ >= 18
#define SPIN_REFERENCE                                                                             \
    "_ZN6mahoqc6posthf19make_spin_referenceITkNS_10RealScalarEdEENS0_13SpinReferenceIT_EERKNS0_"   \
    "12Mp2ReferenceIS3_EEl"
#else
#define SPIN_REFERENCE                                                                             \
    "_ZN6mahoqc6posthf19make_spin_referenceIdEENS0_13SpinReferenceIT_EERKNS0_12Mp2ReferenceIS3_"   \
    "EEl"
#endif
// Its result is no type of C, so that the names are given as labels.
using Reference64 = mahoqc::posthf::SpinReference<mahoqc::Binary64>;
using Determinant64 = mahoqc::posthf::Mp2Reference<mahoqc::Binary64>;
Reference64 real_reference(const Determinant64&, mahoqc::Index) __asm__("__real_" SPIN_REFERENCE);
Reference64 wrapped_reference(const Determinant64&,
                              mahoqc::Index) __asm__("__wrap_" SPIN_REFERENCE);
namespace {
int references = 0;
} // namespace
Reference64 wrapped_reference(const Determinant64& determinant, mahoqc::Index frozen) {
    ++references;
    return real_reference(determinant, frozen);
}

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;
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

template <RealScalar R> posthf::KeptAmplitudes run_amplitudes(const Point<R>& p) {
    return posthf::order_two_amplitudes(p.gradient.method);
}
template <RealScalar R>
bool same_records(const std::vector<posthf::Mp2DensityCheck<R>>& a,
                  const std::vector<posthf::Mp2DensityCheck<R>>& b) {
    return std::ranges::equal(a, b, [](const auto& x, const auto& y) {
        return x.check == y.check && x.matrix == y.matrix && x.spin == y.spin &&
               x.removed_spin == y.removed_spin && x.part == y.part && x.value == y.value &&
               x.limit == y.limit;
    });
}
// The largest share of its limit for each check of a run.
template <RealScalar R>
void share(Shares<R>& shares, const std::vector<posthf::Mp2DensityCheck<R>>& checks,
           const std::string& what) {
    for (const auto& x : checks)
        shares.at_most(std::string(x.check) + (x.part.empty() ? "" : " ") + std::string(x.part),
                       x.value, x.limit, what);
}

// A run that keeps the amplitudes for order two gives the bits of one that does not. Then both
// matrices in their order, from the functions that make them, with any accepted limit; their
// checks; and the plan of the phase.
template <RealScalar R>
void order_two(Shares<R>& shares, const Point<R>& p, const Mp2GradientRun<R>& one, Index core,
               const std::string& what) {
    using posthf::KeptAmplitudes;
    using enum posthf::Mp2Matrices;
    auto options = with<R>(core);
    options.max_order = 2;
    std::vector<rdm::DensityMatrix<R>> found;
    std::vector<posthf::Mp2DensityCheck<R>> checks;
    const Index least =
        std::max({one.plan.energy, posthf::plan_mp2_order_two<R>(one.reference).peak_bytes,
                  posthf::plan_mp2_densities(one.reference, run_amplitudes(p)).peak_bytes,
                  posthf::plan_pair_density<R>(one.reference, run_amplitudes(p),
                                               shell_ranges(p.set, p.gradient.kind))
                      .peak_bytes});
    constexpr Index unit = 1 << 20;
    for (const Index mib : {std::max(Index{1}, (least + unit - 1) / unit), Index{4096}}) {
        options.memory_mib = mib;
        auto run = mp2_gradient_run<R>(view(p), options);
        const auto x = terms_of(run.gradient), y = terms_of(one.gradient);
        for (std::size_t t = 0; t < 10; ++t)
            check(same_matrix(*x[t], *y[t]), what + ": a term depends on the kept amplitudes");
        check(run.energy.total == one.energy.total &&
                  run.corrected_energy == one.corrected_energy &&
                  same_records(run.checks, one.checks) &&
                  std::ranges::equal(run.response.relaxed, one.response.relaxed, same_matrix<R>) &&
                  posthf::test::same_vector(run.occupations[1].spin_summed,
                                            one.occupations[1].spin_summed),
              what + ": a number depends on the kept amplitudes");
        const bool open = p.gradient.method == rohf;
        check(run.densities.kept == (open ? KeptAmplitudes::occupied : KeptAmplitudes::active) &&
                  !run.densities.amplitudes.empty(),
              what + ": the amplitudes for order two");
        std::vector<rdm::DensityMatrix<R>> matrices;
        std::vector<posthf::Mp2DensityCheck<R>> records;
        const rdm::DensityMatrix<R>* object = nullptr;
        mp2_order_two<R>(view(p), run, [&](auto kind, const auto& density, const auto& values) {
            check(run.densities.amplitudes.empty(), what + ": the amplitudes are still there");
            check(kind == (matrices.empty() ? unrelaxed : relaxed) &&
                      (object == nullptr || object == &density),
                  what + ": order of the matrices, or a second one");
            object = &density;
            matrices.push_back(posthf::test::copy(density));
            records.insert(records.end(), values.checks.begin(), values.checks.end());
            check(values.target == (kind == relaxed ? run.corrected_energy : run.energy.total),
                  what + ": the energy that belongs to a matrix");
        });
        check(matrices.size() == 2, what + ": both matrices");
        reject([&] { mp2_order_two<R>(view(p), run, [](auto, const auto&, const auto&) {}); },
               "Inconsistent", internal_error);

        const Mp2GradientPlan& plan = run.plan;
        check(plan.order_two == posthf::plan_mp2_order_two<R>(run.reference).peak_bytes &&
                  plan.densities ==
                      posthf::plan_mp2_densities(run.reference, run_amplitudes(p)).peak_bytes &&
                  plan.contraction ==
                      posthf::plan_pair_density<R>(run.reference, run_amplitudes(p),
                                                   shell_ranges(p.set, p.gradient.kind))
                          .peak_bytes &&
                  plan.energy == one.plan.energy,
              what + ": the plan with order two");
        check(std::max({plan.energy, plan.densities, plan.contraction, plan.order_two}) == least,
              what + ": the least limit with order two");
        check(plan.order_two == least, what + ": order two is not the largest phase");
        require_memory(plan, least);
        reject([&] { require_memory(plan, least - 1); },
               "phase needs at least " + std::to_string(least) + " bytes", invalid_input,
               "mp2.memory_mib");
        if (found.empty()) {
            found = std::move(matrices);
            checks = records;
            continue;
        }
        const auto equal = [&](std::size_t i) {
            for (Index e = 0; e < found[i].values().size(); ++e)
                if (found[i].values()(e) != matrices[i].values()(e))
                    return false;
            return true;
        };
        check(equal(0) && equal(1) && same_records(checks, records),
              what + ": a matrix of order two depends on the limit");
    }
    if (least > unit) { // the whole number of MiB below it, before anything is calculated
        options.memory_mib = (least - 1) / unit;
        reject([&] { (void)mp2_gradient_run<R>(view(p), options); }, "phase needs at least",
               invalid_input, "mp2.memory_mib");
    }
    // The relaxed matrix by a direct filling.
    const posthf::Mp2DensityMatrices<R> matrices(one.reference, p.problem, p.reduction);
    auto t = posthf::mp2_densities<R>(one.reference, p.problem, {run_amplitudes(p), 512});
    using posthf::test::GivenScales;
    using Matrices = std::span<const Matrix<R>>;
    const GivenScales from(one.reference, Matrices(one.densities.correction), t.amplitudes, t.kept),
        to(one.reference, Matrices(one.response.relaxed), t.amplitudes, t.kept);
    const auto direct = matrices.density_two(matrices.rotate_density(one.response.relaxed),
                                             matrices.rotate_amplitudes(t));
    posthf::test::compare_update(shares, found[0], found[1], direct, from, to, what);
    // The records with the limits of order one of the same matrix.
    std::vector<posthf::Mp2DensityCheck<R>> own;
    for (const std::size_t kind : {0U, 1U}) {
        const auto& d = kind == 0 ? one.densities.correction : one.response.relaxed;
        const auto values = matrices.check_two(
            kind == 0 ? unrelaxed : relaxed, found[kind], matrices.rotate_density(d),
            matrices.limits(one.densities, d), check_energies(one));
        own.insert(own.end(), values.checks.begin(), values.checks.end());
    }
    check(same_records(own, checks), what + ": the records of order two");
    share(shares, one.checks, what);
    share(shares, checks, what);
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

    // The records of order one in the order of the design, and the occupations of both matrices.
    const posthf::Mp2DensityMatrices<R> matrices(run.reference, p.problem, p.reduction);
    const posthf::Mp2CheckEnergies<R> energies{
        energy.open_shell ? energy.open_shell->singles : R(0),
        energy.same_spin + energy.opposite_spin, energy.total, run.response.energy_correction};
    auto records = matrices.check_one(run.densities, energies);
    const auto append = [&](const std::vector<posthf::Mp2DensityCheck<R>>& more) {
        records.insert(records.end(), more.begin(), more.end());
    };
    append(matrices.check_one(run.densities, run.response.relaxed, energies));
    for (const std::size_t kind : {0U, 1U}) {
        const auto& d = kind == 0 ? run.densities.correction : run.response.relaxed;
        const auto found = matrices.occupations(d);
        append(matrices.check_occupations(
            kind == 0 ? posthf::Mp2Matrices::unrelaxed : posthf::Mp2Matrices::relaxed, d, found));
        check(posthf::test::same_vector(found.spin_summed, run.occupations[kind].spin_summed) &&
                  std::ranges::equal(found.spins, run.occupations[kind].spins,
                                     posthf::test::same_vector<R>),
              what + ": the occupations");
    }
    check(same_records(records, run.checks), what + ": the records of order one");

    // Singles without any double still give all terms but that of the amplitudes.
    const auto terms = terms_of(run.gradient);
    const bool doubles = largest(*terms[7]) > R(0);
    check(largest(*terms[5]) > R(0) && largest(*terms[6]) > R(0) && largest(*terms[8]) > R(0) &&
              (largest(*terms[9]) > R(0)) == !recipe.cutoff.empty() &&
              doubles == (run.energy.same_spin + run.energy.opposite_spin != R(0)),
          what + ": a correlation term without a contribution");

    const auto kept =
        posthf::mp2_densities<R>(run.reference, p.problem, {posthf::KeptAmplitudes::active, 512});
    const Terms scale = given_scales<R>(
        source, p.molecule, given_of(run.response, run.reference, kept), Modes(p.reduction));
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
    // An accepted limit changes no number of densities, response or gradient; a large one is in
    // order_two.
    {
        const auto other = mp2_gradient_run<R>(view(p), with<R>(core, 1));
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
    order_two(shares, p, run, core, what);
    std::cout << scalar_traits<R>::name << ' ' << what << ": largest component "
              << text(largest(run.gradient.total)) << ", E(2) " << text(run.energy.correlation)
              << ", E_rc-E_raw " << text(run.response.energy_correction) << ", net torque "
              << text(run.gradient.diagnostics.net_torque[0]) << '\n';
}

// The molecules of one reference, or of all if there is none.
using Only = std::optional<scf::Method>;
template <RealScalar R>
void molecules(const Only& only, const std::optional<Index>& core) { // without a core: both
    Shares<R> shares;
    for (const Recipe& recipe : {water(), hydroxyl(uhf), amidogen(rohf), hydrogens(rhf),
                                 hydrogens(uhf), hydrogens(rohf)}) {
        if (only && *only != recipe.method)
            continue;
        const Point<R> p(recipe);
        const auto source =
            remembered(scf_gradient::detail::kernels<R>(p.molecule, p.set, p.gradient.kind));
        if (!core || *core == 0)
            molecule<R>(shares, recipe, p, source, 0);
        // The cation of H4 as ROHF with a core has singles alone.
        if ((!core || *core == 1) && (recipe.cutoff.empty() || recipe.method == rohf))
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
    named({1, 2, 3, 10}, "order-two");
    named({9, 9, 10, 10}, "contraction");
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
    // Order two is planned with the other phases: more than one MiB, before the energy.
    for (const Index order : {0, 3, -1}) {
        auto wrong = with<R>(0);
        wrong.max_order = order;
        reject([&] { (void)mp2_gradient_run<R>(view(p), wrong); }, "of another order",
               internal_error);
    }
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

// A reference for the energy or its planner that does not fit together, or not to the determinant,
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
        reject([&] { (void)posthf::mp2<R>(determinant, spins, 512); }, "Inconsistent",
               internal_error);
        reject([&] { (void)posthf::mp2<R>(determinant, spins, 0); }, "memory limit out of range",
               invalid_input, "mp2.memory_mib");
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
    const auto compare = [&] { require_same_overlap(p.result, p.reduction, "MP2"); };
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
    { // no eigenvalue at all, in one or in both
        auto none = scf::ScfResult<R>{};
        reject([&] { require_same_overlap(none, p.reduction, "MP2"); }, "another overlap reduction",
               internal_error);
        reject([&] { require_same_overlap(none, scf::Orthogonalization<R>{}, "MP2"); },
               "another overlap reduction", internal_error);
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

// One reduction of the overlap for the response and the gradient, that of the point, and one
// reference for all that is calculated.
void one_reduction() {
    for (const Recipe& recipe : {water(), hydrogens(rohf)}) {
        const Point<Binary64> p(recipe);
        watched = &p.data.one_electron.overlap;
        reductions = references = 0;
        auto options = with<Binary64>(0);
        options.max_order = 2;
        auto run = mp2_gradient_run<Binary64>(view(p), options);
        mp2_order_two<Binary64>(view(p), run, [](auto, const auto&, const auto&) {});
        check(reductions == 0, recipe.name + ": a second overlap reduction");
        check(references == 1, recipe.name + ": a second reference");
        // The counter sees one where one is made.
        (void)scf_gradient::hf_gradient<Binary64>(p.gradient);
        check(reductions == 1, recipe.name + ": the counter of the reductions");
        watched = nullptr;
    }
}

// The checks of the matrices stop a run, each in its place: those of the unrelaxed matrix before
// the response, the occupations after it and before the contraction, those of order two before the
// matrix is handed on.
template <RealScalar R> void failed_checks() {
    auto unsolved = with<R>(0);
    unsolved.response_iterations = 1;
    unsolved.response_threshold = scalar_traits<R>::epsilon();
    // Equal eigenvalues of the overlap in the wrong order, by rounding: no limit for the metric.
    // The response, which would refuse its options, is not reached.
    Recipe helium{
        "He", {"He"}, {{"0", "0", "0"}}, {{0, 0, {"1.2"}, {"1"}}, {0, 1, {"0.9"}, {"1"}}}};
    Point<R> he(helium);
    const R one = he.reduction.spectrum(1);
    he.reduction.spectrum(1) = one + R(4) * scalar_traits<R>::epsilon();
    check(he.reduction.spectrum(1) > he.reduction.spectrum(2), "He: equal eigenvalues");
    auto refused = with<R>(0);
    refused.response_iterations = 0;
    reject([&] { (void)mp2_gradient_run<R>(view(he), refused); },
           "MP2 density check trace, unrelaxed, spin summed: an operand", numerical_failure);

    // Another frame: the sum over the spins is wrong. A mode that the contraction would refuse.
    Point<R> p(amidogen(rohf));
    for (Index i = 0; i < p.reduction.x.rows(); ++i)
        p.reduction.x(i, 0) *= R(2);
    p.reduction.retained(0, 0) = scalar_traits<R>::largest() * R(2);
    reject([&] { (void)mp2_gradient_run<R>(view(p), unsolved); }, "did not converge",
           not_converged);
    reject([&] { (void)mp2_gradient_run<R>(view(p), with<R>(0)); },
           "MP2 density check occupations, unrelaxed, spin summed: value=", numerical_failure);

    const Point<R> good(amidogen(rohf));
    auto options = with<R>(0);
    options.max_order = 2;
    for (const bool later : {false, true}) {
        auto run = mp2_gradient_run<R>(view(good), options);
        (later ? run.response.energy_correction : run.energy.total) += R(1000);
        int used = 0;
        reject(
            [&] {
                mp2_order_two<R>(view(good), run, [&](auto, const auto&, const auto&) { ++used; });
            },
            std::string("MP2 density check energy_two, ") + (later ? "relaxed" : "unrelaxed"),
            numerical_failure);
        check(used == (later ? 1 : 0), "a matrix of order two is handed on before its checks");
    }
}

// Parts of a run that do not fit together are refused by order two before the amplitudes are taken,
// and then the run is good for a second call. An ordinary run leaves the flag of an overflow alone.
template <RealScalar R> void refused_order_two() {
    const Point<R> p(hydrogens(rohf));
    auto options = with<R>(0);
    options.max_order = 2;
    const auto clear = [] {
        std::feclearexcept(FE_ALL_EXCEPT);
#if defined(MAHOQC_ENABLE_MPFR)
        mpfr_clear_flags();
#endif
    };
    const auto quiet = [](const char* what) {
        bool raised = std::fetestexcept(FE_OVERFLOW) != 0;
#if defined(MAHOQC_ENABLE_MPFR)
        raised = raised || mpfr_overflow_p() != 0;
#endif
        check(!raised, std::string("the flag of an overflow: ") + what);
    };
    clear();
    auto run = mp2_gradient_run<R>(view(p), options);
    if (scalar_traits<R>::precision() <= 113) // the eigensolver of MPLAPACK sets it with MPFR
        quiet("the run");
    int used = 0;
    const auto use = [&](auto, const auto&, const auto&) { ++used; };
    const auto copied = [](const std::vector<posthf::AmplitudeBlock<R>>& from) {
        std::vector<posthf::AmplitudeBlock<R>> out;
        for (const auto& block : from)
            out.push_back({block.extents, block.values.clone()});
        return out;
    };
    const auto good = copied(run.densities.amplitudes);
    const auto unchanged = [&](std::size_t from) {
        bool same = run.densities.kept == posthf::KeptAmplitudes::occupied &&
                    run.densities.amplitudes.size() == good.size();
        for (std::size_t b = from; same && b < good.size(); ++b)
            same = run.densities.amplitudes[b].extents == good[b].extents &&
                   posthf::test::same_vector(run.densities.amplitudes[b].values, good[b].values);
        check(same && used == 0, "a refusal of order two changed the run");
    };
    const auto refuse = [&](std::string_view text) {
        reject([&] { mp2_order_two<R>(view(p), run, use); }, text, internal_error);
    };
    // The doubles are the first block with one value, the others stay.
    run.densities.amplitudes[0].values = linalg::Vector<R>(1);
    refuse("Inconsistent");
    unchanged(1);
    check(run.densities.amplitudes[0].values.size() == 1, "a refusal took the doubles");
    run.densities.amplitudes = copied(good);
    for (std::vector<Matrix<R>>* list : {&run.densities.correction, &run.response.relaxed}) {
        Matrix<R> kept = std::move(list->back());
        list->back() = Matrix<R>(1, 1);
        refuse("Inconsistent");
        unchanged(0);
        list->pop_back();
        refuse("Inconsistent");
        unchanged(0);
        list->push_back(std::move(kept));
    }
    run.densities.spin_summed = true;
    refuse("Inconsistent");
    unchanged(0);
    run.densities.spin_summed = false;
    // A limit of order one that is missing or there twice, in every place.
    const auto records = run.checks;
    for (std::size_t i = 0; i < records.size(); ++i) {
        if (records[i].check != "trace" && records[i].check != "energy_one")
            continue;
        run.checks.erase(run.checks.begin() + static_cast<std::ptrdiff_t>(i));
        refuse("Inconsistent");
        unchanged(0);
        run.checks = records;
        run.checks.push_back(records[i]);
        refuse("Inconsistent");
        unchanged(0);
        run.checks = records;
    }
    reject([&] { mp2_order_two<R>(view(p), run, nullptr); }, "no use for the matrices",
           internal_error);
    unchanged(0);
    clear();
    mp2_order_two<R>(view(p), run, use);
    quiet("order two");
    check(used == 2, "order two after refusals");
    // Without amplitudes for it.
    auto one = mp2_gradient_run<R>(view(p), with<R>(0));
    reject([&] { mp2_order_two<R>(view(p), one, use); }, "Inconsistent", internal_error);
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

// The response is linear in D(0) and Theta. Both smaller by a power of two, with a threshold that
// is smaller by the same factor, give the same steps and the same bits, smaller by this factor: no
// element of D, of the energy-weighted density or of the matrix of the dropped modes is left out
// for its size.
template <RealScalar R> void small_densities() {
    // In binary32 a smaller factor would leave the normal numbers.
    const R factor =
        math::integer_power(R(2), Index(scalar_traits<R>::precision() < 53 ? -40 : -200));
    for (const Recipe& recipe : {water(), amidogen(rohf), hydrogens(uhf)}) {
        const Point<R> p(recipe);
        const auto reference = posthf::make_spin_reference<R>(
            {p.problem, p.result, p.options, nullptr, nullptr}, Index(0));
        auto mp2 = posthf::mp2_densities<R>(reference, p.problem);
        const auto defaults = with<R>(0);
        const auto run = [&](const R& threshold) {
            return response_gradient::relaxed_densities<R>(
                response_view(reference), response_view(mp2), p.problem, p.reduction, nullptr,
                {threshold, defaults.response_iterations, false});
        };
        const auto whole = run(defaults.response_threshold);
        for (auto* list : {&mp2.correction, &mp2.theta})
            for (Matrix<R>& m : *list)
                for (Index q = 0; q < m.columns(); ++q)
                    for (Index i = 0; i < m.rows(); ++i)
                        m(i, q) *= factor;
        const response_gradient::RelaxedDensities<R> little =
            run(factor * defaults.response_threshold);
        const auto same_but_scaled = [&](const Matrix<R>& a, const Matrix<R>& b, const char* what) {
            for (Index q = 0; q < a.columns(); ++q)
                for (Index i = 0; i < a.rows(); ++i)
                    check(b(i, q) == factor * a(i, q),
                          recipe.name + ": small densities, " + std::string(what));
        };
        for (std::size_t at = 0; at < whole.relaxed_ao.size(); ++at)
            same_but_scaled(whole.relaxed_ao[at], little.relaxed_ao[at], "D");
        same_but_scaled(whole.energy_weighted_correlation, little.energy_weighted_correlation,
                        "energy-weighted density");
        check(whole.truncation_correlation.has_value() == !recipe.cutoff.empty() &&
                  little.truncation_correlation.has_value() == !recipe.cutoff.empty(),
              recipe.name + ": the matrix of the dropped modes");
        if (whole.truncation_correlation)
            same_but_scaled(*whole.truncation_correlation, *little.truncation_correlation,
                            "matrix of the dropped modes");
    }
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
        // Order two without a double, for He in one single orbital.
        auto options = with<R>(core);
        options.max_order = 2;
        auto second = mp2_gradient_run<R>(view(p), options);
        int used = 0;
        mp2_order_two<R>(view(p), second, [&](auto, const auto& density, const auto& values) {
            ++used;
            const Index electrons = p.problem.n_alpha + p.problem.n_beta;
            check(density.orbitals() == p.result.coefficients.columns() &&
                      (recipe.method == rohf ||
                       values.whole_trace == math::from_integer<R>(electrons * (electrons - 1))),
                  recipe.name + ": the matrix of a determinant");
        });
        check(used == 2, recipe.name + ": order two without a double");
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
        given_scales<R>(source, p.molecule, given_of(first.response, turned, first_mp2), modes);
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
        given_scales<R>(source, p.molecule, given_of(second.response, turned, second_mp2), modes);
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
    Shares<R> shares;
    for (const Recipe& recipe : {symmetric_recipe(rhf), symmetric_recipe(rohf)}) {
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
        // With labels the species are checked, without them they are not.
        const auto species = [](const Mp2GradientRun<R>& run) {
            return std::ranges::count(run.checks, "species", &posthf::Mp2DensityCheck<R>::check);
        };
        check(species(a) == (recipe.method == rohf ? 4 : 1) && species(b) == 0,
              recipe.name + ": the checks of the species");
        share(shares, a.checks, recipe.name + ", symmetry on");
        order_two(shares, on, a, Index{1}, recipe.name + ", symmetry on");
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
    shares.print("symmetry on");
}

} // namespace

// Usage: test_mp2_gradient molecules[:rhf|:uhf|:rohf[:0|:1]]|limits[:inputs|:runs|:empty]|frozen|
//            symmetry TYPE
//        TYPE: binary (all of them), binary32, binary64, binary128, 256, 512
//        test_mp2_gradient invariance[:rhf|:uhf|:rohf] binary|512
//        test_mp2_gradient difference-water|difference-oh|difference-nh2 512
int main(int argc, char** argv) {
    try {
        check(argc == 3, "wrong arguments");
        // The two longest modes take a reference behind a colon.
        const std::string given = argv[1];
        const std::size_t colon = given.find(':');
        const std::string mode = given.substr(0, colon);
        std::string reference = colon == std::string::npos ? "" : given.substr(colon + 1);
        std::optional<Index> core; // of `molecules`, behind a second one
        if (mode == "molecules" && (reference.ends_with(":0") || reference.ends_with(":1"))) {
            core = reference.back() - '0';
            reference.resize(reference.size() - 2);
        }
        const std::string_view type = argv[2];
        // And `limits` one of its three parts.
        const bool inputs = reference == "inputs", runs = reference == "runs",
                   empty = reference == "empty", part = inputs || runs || empty;
        check(reference.empty() || reference == "rhf" || reference == "uhf" ||
                  reference == "rohf" || (mode == "limits" && part),
              "wrong arguments");
        const Only only = reference.empty() || part ? std::nullopt
                          : reference == "rhf"      ? Only{rhf}
                          : reference == "uhf"      ? Only{uhf}
                                                    : Only{rohf};
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const auto run = [&]<RealScalar R>(std::type_identity<R>) {
            if (mode == "molecules") {
                molecules<R>(only, core);
                return;
            }
            if (mode == "limits") {
                if (inputs || !part) {
                    limits<R>();
                    planner_inputs<R>();
                    other_reduction<R>();
                }
                if (empty || !part)
                    without<R>();
                if (inputs || empty)
                    return;
                residual_handed_on<R>();
                failed_checks<R>();
                if (scalar_traits<R>::precision() < 512) { // 512 bits would show nothing more
                    refused_order_two<R>();
                    small_densities<R>();
                }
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
        // One component for each reference, with one frozen orbital.
        const auto difference = [](Recipe recipe, const Component& component) {
            // The states: 2Sigma+ for OH, whose hole is in a sigma level with these shells and UHF,
            // and 2B1 for NH2.
            if (recipe.elements.size() == 2)
                recipe.odd = {2, 2};
            else if (recipe.open == 1)
                recipe.odd = {1, 0};
            differences(Center<R>(recipe, {1}), {component});
        };
        if (mode == "invariance")
            invariance<R>(true, parse_decimal<R>("1e-100"), only);
        else if (mode == "difference-water")
            difference(water(), {1, 2});
        else if (mode == "difference-oh")
            difference(hydroxyl(uhf), {1, 0});
        else if (mode == "difference-nh2")
            difference(amidogen(rohf), {0, 1});
        else
            run(std::type_identity<R>{});
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

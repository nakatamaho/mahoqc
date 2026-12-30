#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_GRADIENT_POINTS_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_GRADIENT_POINTS_HPP

// The gradient of second order at one point against differences of the energies of displaced points
// (docs/verification/mp2-gradients.md, "Energy differences"), for the tests and the calibration.

#include "../mp2_gradient.hpp"

#include "contraction_budget.hpp"
#include "gradient_molecule.hpp"

#include <algorithm>
#include <iostream>

namespace mahoqc::app::test {
using namespace mahoqc::scf_gradient::test;
using linalg::Matrix;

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

// Binary128, which the differences of coupled cluster use beside 512 bits
// (docs/verification/cc-gradients.md, "Part D"), has wider steps and limits.
template <RealScalar R> constexpr bool double_step() { return scalar_traits<R>::precision() < 512; }

// ---- the state of a determinant -------------------------------------------------------------

// How many occupied orbitals of alpha and of beta are odd, for functions s and p: tr(C^T S Q C)
// with the projector Q on the p functions along n n^T for three nuclei, n normal to their plane
// (odd under the reflection in it), across the line of two nuclei (odd under half a turn about it,
// pi), and all of them for an atom. These are symmetries of any two or three nuclei, wherever they
// are, so that the numbers are integers at displaced points too. Of more nuclei the plane is that
// of the first three, and the numbers are near integers only.
template <RealScalar R> std::array<R, 2> odd_orbitals(const Point<R>& p) {
    const auto& nuclei = p.molecule.nuclei();
    const auto apart = [&](std::size_t a, std::size_t d) -> R {
        return nuclei[a].position[d] - nuclei[0].position[d];
    };
    std::array<R, 3> axis{};
    if (nuclei.size() == 2)
        for (std::size_t d = 0; d < 3; ++d)
            axis[d] = apart(1, d);
    if (nuclei.size() > 2)
        for (std::size_t d = 0; d < 3; ++d) {
            const std::size_t e = (d + 1) % 3, f = (d + 2) % 3;
            axis[d] = apart(1, e) * apart(2, f) - apart(1, f) * apart(2, e);
        }
    const R square = axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2];
    const Index k = p.problem.overlap.rows();
    std::array<R, 2> out{};
    for (std::size_t s = 0; s < 2; ++s) {
        const Matrix<R>& c = s == 1 && p.result.unrestricted
                                 ? p.result.unrestricted->coefficients_beta
                                 : p.result.coefficients;
        const Index occupied = s == 0 ? p.result.n_alpha : p.result.n_beta;
        Matrix<R> sc(k, occupied);
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, R(1), p.problem.overlap,
                         c.block(0, 0, k, occupied), R(0), sc);
        for (std::size_t shell = 0; shell < p.set.shells().size(); ++shell) {
            const int l = p.set.shells()[shell].angular_momentum;
            check(l <= 1 && p.gradient.kind == basis::FunctionKind::spherical,
                  "the parity is known for s and p functions");
            if (l == 0)
                continue;
            const Index first = p.set.first_function(static_cast<Index>(shell), p.gradient.kind);
            for (std::size_t a = 0; a < 3; ++a)
                for (std::size_t b = 0; b < 3; ++b) {
                    const R along = nuclei.size() == 1 ? R(0) : R(axis[a] * axis[b] / square),
                            q = nuclei.size() > 2 ? along : R(R(a == b ? 1 : 0) - along);
                    // The functions of a p shell are x, z, y (GBS-EQ-012 with m from 1 to -1).
                    const Index at_a = first + static_cast<Index>((3 - a) % 3),
                                at_b = first + static_cast<Index>((3 - b) % 3);
                    for (Index i = 0; i < occupied; ++i)
                        out[s] += sc(at_a, i) * q * c(at_b, i);
                }
        }
    }
    return out;
}
// The state that a recipe names. Returns both numbers as text.
template <RealScalar R> std::string check_state(const Recipe& recipe, const Point<R>& p) {
    if (!recipe.odd)
        return "not stated";
    const auto found = odd_orbitals(p);
    // In binary32 a saddle point keeps a small admixture of the other parity.
    const bool near = recipe.elements.size() > 3 || scalar_traits<R>::precision() < 53;
    const R allowed = near ? R(R(1) / R(8)) : math::integer_power(R(2), Index(-20));
    std::string out;
    for (std::size_t s = 0; s < 2; ++s) {
        const R off = math::abs(R(found[s] - math::from_integer<R>((*recipe.odd)[s])));
        check(off <= allowed, recipe.name + ": another state, " + text(found[s]) +
                                  " odd orbitals of spin " + std::to_string(s));
        out += (s == 0 ? "" : ", ") + std::to_string((*recipe.odd)[s]) + " within " + text(off);
    }
    return out;
}

// What a run contracts, for the scales.
template <RealScalar R>
Given given_of(const response_gradient::RelaxedDensities<R>& response,
               const posthf::SpinReference<R>& reference, const posthf::Mp2Densities<R>& t) {
    Given x;
    const bool closed = response.spin_summed;
    for (std::size_t s = 0; s < 2; ++s) {
        const std::size_t from = closed ? 0 : s;
        x.p[s] = table<R>(reference.spins[from].density);
        x.f[s] = table<R>(reference.spins[from].fock_ao);
        x.d[s] = scaled(table<R>(response.relaxed_ao[from]), closed ? Real64(1) / 2 : Real64(1));
    }
    x.omega_correlation = table<R>(response.energy_weighted_correlation);
    if (response.truncation_correlation)
        x.modes_correlation = table<R>(*response.truncation_correlation);
    x.amplitudes = amplitude_sizes(reference, t);
    return x;
}

// The energies of a determinant: the calls of mp2_gradient_run without the contraction, whose
// derivative integrals would take most of the time, and without the checks of the matrices.
template <RealScalar R>
Mp2GradientRun<R> energies_of(const scf::ScfProblem<R>& problem, const scf::ScfResult<R>& result,
                              const scf::ScfOptions<R>& scf_options,
                              const scf::Orthogonalization<R>& reduction,
                              const Mp2GradientOptions<R>& options,
                              posthf::KeptAmplitudes kept = posthf::KeptAmplitudes::none) {
    const posthf::Mp2Reference<R> determinant{problem, result, scf_options, nullptr, nullptr};
    Mp2GradientRun<R> x;
    x.reference = posthf::make_spin_reference<R>(determinant, options.frozen_core);
    x.energy = posthf::mp2<R>(determinant, {options.frozen_core, options.memory_mib});
    x.densities = posthf::mp2_densities<R>(x.reference, problem, {kept, options.memory_mib});
    x.response = response_gradient::relaxed_densities<R>(
        response_view(x.reference), response_view(x.densities), problem, reduction, nullptr,
        {options.response_threshold, options.response_iterations, false});
    x.corrected_energy = x.energy.total + x.response.energy_correction;
    return x;
}
template <RealScalar R>
Mp2GradientRun<R> energies_of(const Point<R>& p, const Mp2GradientOptions<R>& options) {
    return energies_of<R>(p.problem, p.result, p.options, p.reduction, options);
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
    check(defect(a) < parse_decimal<R>(double_step<R>() ? "1e-25" : "1e-100") && own < R(1) / R(2),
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

// The determinant of a linear molecule turned about its own axis, for functions s and p, so that
// its occupied spaces come as near as they can to those of a center: T(phi) c with T(phi) = T0 +
// cos(phi) T1 + sin(phi) T2, of which the first keeps the part along the axis. An electron missing
// in a pi level costs no energy to turn, and the default start leaves its place to rounding. The
// turned determinant is a solution at the same point with the same energy, which is tested; no
// orbital of the center enters it.
template <RealScalar R>
void turn_about_axis(Point<R>& p, const posthf::SpinReference<R>& center,
                     linalg::ConstMatrixView<R> s) {
    using enum linalg::Transpose;
    const Index k = s.rows();
    const auto& nuclei = p.molecule.nuclei();
    check(nuclei.size() == 2 && p.gradient.kind == basis::FunctionKind::spherical,
          "no linear molecule to turn");
    std::array<R, 3> u{};
    R length(0);
    for (std::size_t d = 0; d < 3; ++d) {
        u[d] = nuclei[1].position[d] - nuclei[0].position[d];
        length += u[d] * u[d];
    }
    for (R& x : u)
        x /= math::sqrt(length);
    std::array<Matrix<R>, 3> t{Matrix<R>(k, k), Matrix<R>(k, k), Matrix<R>(k, k)};
    for (std::size_t shell = 0; shell < p.set.shells().size(); ++shell) {
        const int l = p.set.shells()[shell].angular_momentum;
        const Index first = p.set.first_function(static_cast<Index>(shell), p.gradient.kind);
        check(l <= 1, "the turn is known for s and p functions");
        if (l == 0) {
            t[0](first, first) = R(1);
            continue;
        }
        // The functions of a p shell are x, z, y (GBS-EQ-012 with m from 1 to -1).
        const auto place = [&](std::size_t d) -> Index {
            return first + static_cast<Index>((3 - d) % 3);
        };
        for (std::size_t a = 0; a < 3; ++a)
            for (std::size_t b = 0; b < 3; ++b) {
                t[0](place(a), place(b)) = u[a] * u[b];
                t[1](place(a), place(b)) = R(a == b ? 1 : 0) - u[a] * u[b];
                if (a != b) // the cross product with the axis
                    t[2](place(a), place(b)) = (b == (a + 1) % 3 ? R(-1) : R(1)) * u[3 - a - b];
            }
    }
    const auto product = [](linalg::ConstMatrixView<R> a, linalg::ConstMatrixView<R> b,
                            linalg::Transpose first, linalg::Transpose second) {
        Matrix<R> out(first == none ? a.rows() : a.columns(),
                      second == none ? b.columns() : b.rows());
        linalg::multiply(first, second, R(1), a, b, R(0), out);
        return out;
    };
    scf::ScfResult<R>& x = p.result;
    const std::array<Matrix<R>*, 2> orbitals{
        &x.coefficients, x.unrestricted ? &x.unrestricted->coefficients_beta : &x.coefficients};
    // The sum of the squares of the overlaps is a quadratic form in cos(phi) and sin(phi), since
    // T0 reaches other orbitals than T1 and T2. Its largest value belongs to an eigenvector.
    Matrix<R> form(2, 2);
    for (std::size_t spin = 0; spin < 2; ++spin) {
        const auto& set = center.spins[spin];
        const Matrix<R> sc = product(s, set.coefficients.block(0, 0, k, set.occupied), none, none);
        std::array<Matrix<R>, 2> m;
        for (std::size_t i = 0; i < 2; ++i) {
            const Matrix<R> image =
                product(t[i + 1], orbitals[spin]->block(0, 0, k, set.occupied), none, none);
            m[i] = product(sc, image, transpose, none);
        }
        for (std::size_t i = 0; i < 2; ++i)
            for (std::size_t j = 0; j < 2; ++j)
                for (Index b = 0; b < set.occupied; ++b)
                    for (Index a = 0; a < set.occupied; ++a)
                        form(static_cast<Index>(i), static_cast<Index>(j)) +=
                            m[i](a, b) * m[j](a, b);
    }
    linalg::Vector<R> values(2);
    linalg::symmetric_eigen(form.view(), values.view());
    Matrix<R> turn = std::move(t[0]);
    for (Index q = 0; q < k; ++q)
        for (Index a = 0; a < k; ++a)
            turn(a, q) += form(0, 1) * t[1](a, q) + form(1, 1) * t[2](a, q);
    const auto density = [&](Matrix<R>& d) {
        const Matrix<R> half = product(turn, d, none, none);
        d = product(half, turn, none, transpose);
        for (Index q = 0; q < k; ++q)
            for (Index a = 0; a < q; ++a)
                d(a, q) = d(q, a);
    };
    x.coefficients = product(turn, x.coefficients, none, none);
    density(x.density);
    const auto both = [&](auto& open) {
        density(open.density_alpha);
        density(open.density_beta);
        const auto f = scf::spin_fock<R>(p.problem, p.gradient.method, open.density_alpha,
                                         open.density_beta, false);
        const R energy = f.one_electron + f.two_electron + p.problem.nuclear_repulsion;
        // Rounding only: the turn is exact.
        check(math::abs(R(energy - x.total)) <= R(64) * math::from_integer<R>(k * k) *
                                                    scalar_traits<R>::epsilon() *
                                                    math::max(R(1), R(math::abs(x.total))),
              "the turned determinant has another energy, by " + text(R(energy - x.total)));
    };
    if (x.unrestricted) {
        x.unrestricted->coefficients_beta =
            product(turn, x.unrestricted->coefficients_beta, none, none);
        both(*x.unrestricted);
    } else {
        check(x.restricted_open.has_value(), "a closed shell needs no turn");
        both(*x.restricted_open);
    }
}

// ---- the formula ----------------------------------------------------------------------------

// h/2 of the plan, and its floor in hartree/bohr.
template <RealScalar R> R half_step() {
    return math::integer_power(R(2), Index(double_step<R>() ? -17 : -41));
}
template <RealScalar R> R floor_of_differences() {
    return parse_decimal<R>(double_step<R>() ? "1e-20" : "1e-100");
}
// The displaced points, in units of h/2.
inline constexpr std::array<int, 6> steps{-4, -2, -1, 1, 2, 4};

// One number at the displaced points.
template <RealScalar R> struct Readings {
    std::array<R, 9> at_step{};
    R& operator()(int step) { return at_step[static_cast<std::size_t>(step + 4)]; }
    // The fourth-order difference with the step `width` times h/2.
    R slope(int width) const {
        const auto x = [&](int s) -> const R& { return at_step[static_cast<std::size_t>(s + 4)]; };
        return (R(8) * (x(width) - x(-width)) - (x(2 * width) - x(-2 * width))) /
               (R(12 * width) * half_step<R>());
    }
    // 2 |delta(h) - delta(h/2)| + the floor, for delta(h/2).
    R limit() const { return R(2) * math::abs(R(slope(2) - slope(1))) + floor_of_differences<R>(); }
};

// The largest numbers over the center and the displaced points from which the noise follows.
template <RealScalar R> struct Noise {
    R correction{}, size{}, condition{}, residual{}, sine{};
    void add(const Mp2GradientRun<R>& x) {
        correction = math::max(correction, R(math::abs(x.response.energy_correction)));
        size = math::max(size, R(math::abs(x.energy.total)));
        condition = math::max(condition, x.response.measured.coupling);
        residual = math::max(residual, x.response.response.residual);
    }
    void add(const Noise& x) { // of another molecule, whose energies are subtracted
        correction += x.correction;
        size += x.size;
        condition = math::max(condition, x.condition);
        residual = math::max(residual, x.residual);
        sine = math::max(sine, x.sine);
    }
    R from_residual() const { return R(3) / R(2) * correction / half_step<R>(); }
    R from_rounding(Index k) const {
        return R(3) / R(2) * R(64) * math::from_integer<R>(k) * scalar_traits<R>::epsilon() * size /
               half_step<R>();
    }
    // Both conditions of the plan; a case that misses one has no result.
    void check_below_floor(Index k, const std::string& what) const {
        check(from_residual() < floor_of_differences<R>() &&
                  from_rounding(k) < floor_of_differences<R>(),
              what + ": no result, too much noise, " + text(from_residual()) + " and " +
                  text(from_rounding(k)));
    }
};

// ---- a center and its displaced points ------------------------------------------------------

// The thresholds of the plan, e^(9/10) and e^(4/5) with e = 2^-511, were asked for and applied. Two
// powers of two around each: the numbers of `options` alone would follow any change of them.
template <RealScalar R>
void check_thresholds(const scf::ScfOptions<R>& options, const scf::ScfResult<R>& result,
                      const Mp2GradientRun<R>& x) {
    const auto between = [](const R& t, Index power) -> bool {
        return t < math::integer_power(R(2), power) && t > math::integer_power(R(2), power - 1);
    };
    check(scalar_traits<R>::precision() == 512 && between(options.energy_change, -459) &&
              between(options.orbital_gradient, -408) &&
              between(x.reference.measured.orbital_gradient, -408) &&
              between(x.response.response.threshold, -408),
          "other thresholds than those of the energy differences");
    check(result.history.back().max_residual <= options.orbital_gradient &&
              x.response.response.residual <= x.response.response.threshold,
          "a residual above its threshold");
}
template <RealScalar R> void check_thresholds(const Point<R>& p, const Mp2GradientRun<R>& x) {
    check_thresholds<R>(p.options, p.result, x);
}
// The columns of a list.
template <RealScalar R> Matrix<R> chosen(const Matrix<R>& from, const std::vector<Index>& list) {
    Matrix<R> m(from.rows(), std::ssize(list));
    for (Index q = 0; q < m.columns(); ++q)
        for (Index i = 0; i < m.rows(); ++i)
            m(i, q) = from(i, list[at(q)]);
    return m;
}
// The largest sine^2 between the frozen and between the active spaces of two references.
template <RealScalar R>
R spaces_apart(const posthf::SpinReference<R>& center, const posthf::SpinReference<R>& x,
               linalg::ConstMatrixView<R> overlap, const std::string& what) {
    R apart(0);
    for (std::size_t s = 0; s < center.spins.size(); ++s) {
        const auto &a = center.spins[s], &b = x.spins[s];
        check(a.frozen == b.frozen, what + ": another frozen set");
        for (const auto list : {&posthf::SpinOrbitals<R>::frozen, &posthf::SpinOrbitals<R>::active})
            apart = math::max(apart, sine_squared<R>(chosen(a.coefficients, a.*list),
                                                     chosen(b.coefficients, b.*list), overlap));
    }
    check(apart < math::integer_power(R(2), Index(double_step<R>() ? -6 : -30)),
          what + ": another occupied space, sine^2 " + text(apart));
    return apart;
}

template <RealScalar R> struct Center {
    Recipe recipe;
    Positions<R> where;
    Point<R> point;
    std::vector<Index> cores;
    std::vector<Mp2GradientRun<R>> runs; // one for each core

    // Every run at the thresholds of the energy differences, its energies those of energies_of, and
    // no net torque where the rule for it holds.
    Center(const Recipe& r, const std::vector<Index>& frozen)
        : recipe(r), where(positions<R>(r)), point(r, where, false, true), cores(frozen) {
        // One mode of the four hydrogens and none of the others.
        const Index lost = recipe.cutoff.empty() ? 0 : 1;
        check(point.reduction.dropped.columns() == lost &&
                  point.reduction.retained.columns() == functions() - lost,
              recipe.name + ": the dropped modes");
        std::cout << recipe.name << ": SCF steps " << point.result.history.size() << ", residual "
                  << text(point.result.history.back().max_residual) << ", odd orbitals "
                  << check_state(recipe, point) << std::endl;
        for (const Index core : cores) {
            runs.push_back(mp2_gradient_run<R>(view(point), options(core)));
            const auto &run = runs.back(), same = energies_of(point, options(core));
            check_thresholds(point, run);
            std::cout << what(core) << ": r_F " << text(run.response.measured.coupling) << " s_z "
                      << text(run.response.response.residual) << std::endl;
            check(same.energy.total == run.energy.total &&
                      same.corrected_energy == run.corrected_energy,
                  what(core) + ": other energies than those of the run");
            check(run.gradient.diagnostics.torque_rule, what(core) + ": no rule for the torque");
            check(torque(run) <= floor_of_differences<R>(),
                  what(core) + ": net torque " + text(torque(run)));
        }
    }
    Center(const Center&) = delete;
    Center& operator=(const Center&) = delete;

    static R torque(const Mp2GradientRun<R>& run) {
        R most(0);
        for (const R& t : run.gradient.diagnostics.net_torque)
            most = math::max(most, R(math::abs(t)));
        return most;
    }
    std::string what(Index core) const { return recipe.name + ", core " + std::to_string(core); }
    Mp2GradientOptions<R> options(Index core) const {
        auto o = with<R>(core);
        o.response_threshold = point.options.orbital_gradient;
        return o;
    }
    Index functions() const { return point.problem.overlap.rows(); }

    // The energies with one coordinate moved by a number of h/2. Each point has an SCF of its own
    // from the default start. One with another retained rank, other frozen columns or other
    // occupied spaces than the center makes the case invalid.
    struct Displaced {
        R hartree_fock, repulsion;           // the determinant, and the nuclei alone
        std::vector<Mp2GradientRun<R>> runs; // one for each core
    };
    Displaced displaced(std::size_t atom, std::size_t direction, int step,
                        std::vector<Noise<R>>& noise) const {
        auto moved = where;
        moved.at(atom).at(direction) += R(step) * half_step<R>();
        Point<R> p(recipe, moved, false, true);
        check(p.reduction.dropped.columns() == point.reduction.dropped.columns(),
              recipe.name + ": another retained space");
        // One hole or one electron in a pi level.
        const bool turned = recipe.elements.size() == 2 && recipe.open == 1 &&
                            distance(p.result) >= math::integer_power(R(2), Index(-30));
        if (turned)
            turn_about_axis<R>(p, runs.front().reference, point.data.one_electron.overlap);
        const std::string state = check_state(recipe, p);
        Displaced out{p.result.total, p.problem.nuclear_repulsion, {}};
        for (std::size_t c = 0; c < cores.size(); ++c) {
            out.runs.push_back(energies_of(p, options(cores[c])));
            const auto &x = out.runs.back(), &center = runs[c];
            check_thresholds(p, x);
            const R apart = spaces_apart<R>(center.reference, x.reference,
                                            point.data.one_electron.overlap, what(cores[c]));
            std::cout << "  " << atom << ' ' << direction << " at " << step << " h/2, core "
                      << cores[c] << ": SCF steps " << p.result.history.size()
                      << (turned ? ", turned about the axis" : "") << ", odd orbitals " << state
                      << ", retained " << p.reduction.retained.columns() << ", frozen "
                      << x.reference.spins.front().frozen.size() << ", r_F "
                      << text(x.response.measured.coupling) << " s_z "
                      << text(x.response.response.residual) << ", sine^2 of the occupied spaces "
                      << text(apart)
                      << "\n    E_raw " // every digit, so that the slopes can be formed again
                      << format_decimal(x.energy.total) << " E_rc "
                      << format_decimal(x.corrected_energy) << std::endl;
            noise[c].add(x);
            noise[c].sine = math::max(noise[c].sine, apart);
        }
        return out;
    }

  private:
    // Between the whole occupied spaces of a determinant and of the center, as sine_squared.
    R distance(const scf::ScfResult<R>& x) const {
        R apart(0);
        const auto& spins = runs.front().reference.spins;
        for (std::size_t s = 0; s < spins.size(); ++s) {
            const Matrix<R>& c =
                s == 1 && x.unrestricted ? x.unrestricted->coefficients_beta : x.coefficients;
            std::vector<Index> all;
            for (Index i = 0; i < spins[s].occupied; ++i)
                all.push_back(i);
            apart =
                math::max(apart, sine_squared<R>(chosen(spins[s].coefficients, all), chosen(c, all),
                                                 point.data.one_electron.overlap));
        }
        return apart;
    }
};

// One number of the gradient against the difference quotient of one energy. Returns the error.
template <RealScalar R>
R against(const Readings<R>& energy, const R& analytic, const char* kind, const std::string& what) {
    const R error = math::abs(R(analytic - energy.slope(1)));
    std::cout << "  " << kind << ": error " << text(error) << " limit " << text(energy.limit())
              << '\n';
    check(error <= energy.limit(), what + ": the gradient is not the slope of " + kind);
    // The limit grows with the truncation of the formula: a wide one would show nothing.
    check(energy.limit() < parse_decimal<R>(double_step<R>() ? "1e-15" : "1e-40"),
          what + ": differences without resolution");
    return error;
}

using Component = std::pair<std::size_t, std::size_t>; // nucleus, direction

// The components of a molecule against the fourth-order differences with h = 2^-40 and 2^-41 bohr,
// for E_raw and for E_rc apart, all cores from the same determinants.
template <RealScalar R>
void differences(const Center<R>& center, const std::vector<Component>& components) {
    const std::size_t cores = center.cores.size();
    std::vector<R> needed(cores, R(0)); // error over limit without the correlation part of M
    for (const auto& [atom, direction] : components) {
        std::vector<std::array<Readings<R>, 2>> energies(cores);
        std::vector<Noise<R>> noise(cores);
        for (std::size_t c = 0; c < cores; ++c)
            noise[c].add(center.runs[c]);
        for (const int step : steps) {
            const auto found = center.displaced(atom, direction, step, noise).runs;
            for (std::size_t c = 0; c < cores; ++c) {
                energies[c][0](step) = found[c].energy.total;
                energies[c][1](step) = found[c].corrected_energy;
            }
        }
        for (std::size_t c = 0; c < cores; ++c) {
            const auto& g = center.runs[c].gradient;
            const Index d = static_cast<Index>(direction), a = static_cast<Index>(atom);
            const std::string what = center.what(center.cores[c]);
            const R analytic = g.total(d, a);
            std::cout << what << ", nucleus " << atom << " direction " << direction << ": "
                      << text(analytic) << " hartree/bohr, correlation part "
                      << text(R(analytic - g.reference.total(d, a))) << "; r_F "
                      << text(noise[c].condition) << " s_z " << text(noise[c].residual) << " noise "
                      << text(noise[c].from_residual()) << " and "
                      << text(noise[c].from_rounding(center.functions()))
                      << "; sine^2 of the spaces " << text(noise[c].sine) << ", net torque "
                      << text(center.torque(center.runs[c])) << '\n';
            noise[c].check_below_floor(center.functions(), what);
            against(energies[c][0], analytic, "E_raw", what);
            against(energies[c][1], analytic, "E_rc", what);
            std::cout << "  slopes apart by "
                      << text(R(math::abs(R(energies[c][0].slope(1) - energies[c][1].slope(1)))))
                      << std::endl;
            needed[c] = math::max(
                needed[c], R(math::abs(R(analytic - g.truncation(d, a) - energies[c][0].slope(1))) /
                             energies[c][0].limit()));
        }
    }
    if (center.point.reduction.dropped.columns() == 0)
        return;
    for (std::size_t c = 0; c < cores; ++c) {
        std::cout << center.what(center.cores[c])
                  << ": without the correlation part of the dropped modes the error is "
                  << text(needed[c]) << " limits\n";
        check(needed[c] > R(1000), center.what(center.cores[c]) +
                                       ": the correlation part of the dropped modes is not needed");
    }
}

} // namespace mahoqc::app::test

#endif

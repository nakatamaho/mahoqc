// The orbital response of ROHF against the numbers of the independent verifier,
// tools/reference/mp2_gradient_rohf.py, and against itself for other orbitals of the same
// determinant: RSP-EQ-012 to RSP-EQ-019, RSP-EQ-117, RSP-EQ-118 and RSP-EQ-120. Budgets, cases and
// limits: docs/verification/mp2-gradients.md, "Budgets of part B2" and "Tests of the ROHF
// response". No model is left out in any type.
#include "fixture_scales.hpp"
#include "rohf_comparison.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <map>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;
using response_gradient::detail::CommonRotations;

template <RealScalar R> const JsonValue& written_scales(const JsonValue& json) {
    return member(member(json, "scales"),
                  scalar_traits<R>::precision() == 24 ? "binary32" : "wider");
}

// The scales that this test forms for molecules, on every model of the file.
void own_scales(const JsonValue& file) {
    int count = 0;
    for (const auto& json : member(file, "models").elements()) {
        const Model<Binary64> m(json);
        const JsonValue &scales = member(json, "scales"), &response = member(json, "response");
        for (const bool narrow : {true, false}) {
            const Real64 e = math::integer_power(Real64(Real64(1) / 2), Index(narrow ? 23 : 52));
            const JsonValue& written = member(scales, narrow ? "binary32" : "wider");
            const Propagation own(m.orbitals(), m.densities(), m.problem(), m.condition, e);
            SixDigits six(m.name + (narrow ? ", binary32" : ", wider"));
            six.lower(own.reference(), lower(member(scales, "reference"), m.k, true), true);
            check((own.gap() && own.usable()) == !written.is_null(), m.name + ": scales or none");
            if (!written.is_null()) {
                const std::vector<Binary64> z = numbers<Binary64>(member(response, "solution"));
                six.sets(own.scales(z), read_scales(written, m.k, m.n, true), true);
                six.sets(own.factors(z), read_scales(member(scales, "solution"), m.k, m.n, false),
                         false, own.condition_terms());
                for (std::size_t i = 0; i < 2; ++i) {
                    std::vector<Binary64> v;
                    for (const Index x : integers(member(response, "vectors").elements().at(i)))
                        v.push_back(static_cast<Binary64>(x));
                    six.list(own.product(v),
                             numbers<Binary64>(member(written, "product").elements().at(i)));
                }
                six.number(own.residual(z),
                           number<Binary64>(member(written, "residual").string_value()), 0);
            }
            count += six.count();
        }
    }
    std::cout << count << " scales of this test agree with those of the file\n";
}

template <RealScalar R> struct Reference {
    std::vector<Matrix<R>> relaxed, projected;
    Matrix<R> energy_weighted, energy_weighted_correlation, truncation, truncation_correlation;
    std::vector<R> z, y, conditions;
    std::array<std::vector<R>, 2> vectors, products;
    Matrix<R> matrix;
    R correction, inverse_norm, missing_symmetry;
    struct Multiplier {
        std::size_t set;
        Index core, active;
        R value;
    };
    std::vector<Multiplier> multipliers;

    explicit Reference(const Model<R>& m) {
        const JsonValue &json = m.json, &response = member(json, "response");
        z = numbers<R>(member(response, "solution"));
        y = numbers<R>(member(response, "right_hand_side"));
        conditions = numbers<R>(member(response, "conditions"));
        for (std::size_t i = 0; i < 2; ++i) {
            for (const Index x : integers(member(response, "vectors").elements().at(i)))
                vectors[i].push_back(math::from_integer<R>(x));
            products[i] = numbers<R>(member(response, "products").elements().at(i));
        }
        matrix = triangle<R>(member(response, "matrix"), std::ssize(z));
        inverse_norm = number<R>(member(response, "inverse_norm").string_value());
        missing_symmetry = number<R>(member(response, "missing_symmetry").string_value());
        correction =
            number<R>(member(member(json, "energies"), "residual_correction").string_value());
        energy_weighted = triangle<R>(member(json, "energy_weighted"), m.k);
        truncation = columns<R>(member(json, "truncation"), m.k);
        energy_weighted_correlation = energy_weighted.clone();
        truncation_correlation = truncation.clone();
        bool correlated = false;
        for (std::size_t set = 0; set < 2; ++set) {
            const JsonValue& spin = member(json, "spins").elements().at(set);
            relaxed.push_back(triangle<R>(member(spin, "relaxed"), m.k));
            projected.push_back(triangle<R>(member(spin, "projected"), m.n));
            for (const auto& x : member(spin, "core_multipliers").elements())
                multipliers.push_back({set, integer(x.elements().at(0)),
                                       integer(x.elements().at(1)),
                                       number<R>(x.elements().at(2).string_value())});
            // Without the reference part, by sums of this test.
            const SpinData<R>& s = m.spins[set];
            const Matrix<R> fp = sums(s.fock_ao, s.density), pfp = sums(s.density, fp);
            for (Index q = 0; q < m.k; ++q)
                for (Index p = 0; p < m.k; ++p) {
                    energy_weighted_correlation(p, q) -= pfp(p, q);
                    truncation_correlation(p, q) -= R(2) * fp(p, q);
                }
            for (const Matrix<R>* a : {&s.correction, &s.theta})
                correlated = correlated || !same(*a, Matrix<R>(a->rows(), a->columns()));
        }
        // The rounded difference is not zero where the exact one is.
        if (!correlated) {
            energy_weighted_correlation = Matrix<R>(m.k, m.k);
            truncation_correlation = Matrix<R>(m.k, m.k);
        }
    }
};

// The model with the occupied orbitals of each spin moved on by one column, a cyclic permutation:
// every column has another place, frozen ones too. Nothing over functions or common orbitals knows.
template <RealScalar R> void permute(Model<R>& m, Reference<R>& want) {
    for (std::size_t set = 0; set < 2; ++set) {
        SpinData<R>& s = m.spins[set];
        const Index o = s.occupied;
        const auto from = [o](Index p) -> Index { return p < o ? (p + 1) % o : p; };
        const auto to = [o](Index p) -> Index { return p < o ? (p + o - 1) % o : p; };
        const auto columns_of = [&](const Matrix<R>& a) {
            Matrix<R> b(a.rows(), a.columns());
            for (Index q = 0; q < a.columns(); ++q)
                for (Index p = 0; p < a.rows(); ++p)
                    b(p, q) = a(p, from(q));
            return b;
        };
        const auto both = [&](const Matrix<R>& a) {
            Matrix<R> b(a.rows(), a.columns());
            for (Index q = 0; q < a.columns(); ++q)
                for (Index p = 0; p < a.rows(); ++p)
                    b(p, q) = a(from(p), from(q));
            return b;
        };
        s.c = columns_of(s.c);
        s.theta = columns_of(s.theta);
        // The rows of U are common orbitals.
        s.rotation = columns_of(s.rotation);
        s.fock = both(s.fock);
        s.correction = both(s.correction);
        Vector<R> levels(m.n);
        for (Index p = 0; p < m.n; ++p)
            levels(p) = s.levels(from(p));
        s.levels = std::move(levels);
        for (std::vector<Index>* list : {&s.frozen, &s.active}) {
            for (Index& p : *list)
                p = to(p);
            std::ranges::sort(*list);
        }
        for (auto& x : want.multipliers)
            if (x.set == set) {
                const Index old = x.core;
                x.core = to(x.core);
                x.active = to(x.active);
                check(x.core != old, m.name + ": the permutation leaves a frozen column");
            }
    }
}

template <RealScalar R> class Fixture {
  public:
    Fixture(const JsonValue& file, const JsonValue& closed) : file_(file), closed_(closed) {}

    // One of `parts` parts of the models, for the time of one test.
    void run(std::size_t part, std::size_t parts) {
        const auto& models = member(file_, "models").elements();
        check(models.size() == 26, "26 models");
        for (std::size_t i = part; i < models.size(); i += parts) {
            Model<R> m(models[i]);
            Reference<R> want(m);
            original_ = &m;
            model(m, want, "");
            original_ = nullptr;
            no_correlation(models[i]);
            partner(models[i]);
            turned(models[i], want);
            permute(m, want);
            model(m, want, ", permuted");
        }
        shares_.print("fixture");
        std::cout << "  indefinite " << seen_["indefinite"] << ", negative curvature observed "
                  << seen_["negative curvature"] << '\n';
    }

  private:
    using G = Guard<R>;
    using T = Twofold<G>;

    // Everything that is compared with the file, and the numbers of the run that this needs.
    void model(Model<R>& m, const Reference<R>& want, const std::string& kind) {
        const CommonDense<G> dense(m.orbitals(), m.densities(), m.problem());
        // The scales of the data and of the unit vectors do not depend on the sums.
        const Propagation own(m.orbitals(), m.densities(), m.problem(),
                              math::convert<Binary64>(m.condition), epsilon64<R>());
        for (const bool compensated : {false, true}) {
            if (compensated && &m != original_)
                continue; // the order of the columns and the sums have nothing to do with each
                          // other
            m.options.compensated = compensated;
            compare(m, want, dense, own, m.name + kind);
        }
    }
    void compare(const Model<R>& m, const Reference<R>& want, const CommonDense<G>& dense,
                 const Propagation& own, const std::string& name) {
        const JsonValue& json = m.json;
        const bool compensated = m.options.compensated;
        const RelaxedDensities<R> x = m.run();
        const auto orbitals = m.orbitals();
        const auto densities = m.densities();
        const auto problem = m.problem();
        const CommonRun<R> run(orbitals, densities, problem, m.n < m.k, m.options, x, name);
        const Equation<R>& equation = run.equation;
        const Index size = std::ssize(want.z);
        check(equation.size() == size && dense.size() == size, name + ": unknowns");
        shapes(m, x, name);
        observations(m, x, name);
        const JsonValue& written = written_scales<R>(json);
        if (written.is_null()) {
            check(size == 0, name + ": scales are missing");
            nothing(m, x, name);
            return;
        }
        const ScaleSet s = read_scales(written, m.k, m.n, true),
                       w = read_scales(member(member(json, "scales"), "solution"), m.k, m.n, false);
        const Budget<R> budget(s, w);
        const R e = scalar_traits<R>::epsilon();
        const auto near = [&](const std::string& what, const R& a, const R& b, Real64 scale) {
            shares_.at_most(what, R(a - b), R(e * convert<R>(scale)), name);
        };

        // What does not contain z.
        for (std::size_t i = 0; i < want.multipliers.size(); ++i) {
            const auto& [set, core, active, value] = want.multipliers[i];
            const Matrix<R>& d = x.relaxed[set];
            check(d(core, active) == d(active, core), name + ": D_mi is not symmetric");
            near("D_mi", d(core, active), value, s.core_multipliers[i]);
        }
        const CommonRotations<R>& common = *equation.common();
        for (Index i = 0; i < size; ++i) {
            near("g", common.conditions()(i), want.conditions[at(i)], s.conditions[at(i)]);
            near("y", equation.right_hand_side()(i), want.y[at(i)], s.right_hand_side[at(i)]);
        }
        for (std::size_t spin = 0; spin < 2; ++spin)
            for (Index q = 0; q < m.n; ++q)
                for (Index p = 0; p < m.n; ++p)
                    near("f^", common.projected(spin)(p, q), want.projected[spin](p, q),
                         s.projected[spin](p, q));
        for (const auto& [r, p, spins] : dense.pairs)
            for (std::size_t spin = 0; spin < 2; ++spin) {
                const Matrix<R>&f = common.projected(spin), &g = common.projected(1 - spin);
                const bool both = spins[0] && spins[1];
                check(!spins[spin] || (f(r, p) == f(p, r) && f(r, p) == (both ? -g(r, p) : R(0))),
                      name + ": f^ does not fulfil the conditions exactly");
            }
        products(equation, want, dense, written, name);
        for (Index c = 0; c < size; ++c) {
            std::vector<R> unit(at(size)), column;
            unit[at(c)] = R(1);
            for (Index r = 0; r < size; ++r)
                column.push_back(want.matrix(r, c));
            product(equation, unit, column, own.unit_products()[at(c)], name);
        }

        // z, and everything that contains it.
        const Vector<R>& z = run.z();
        const R sigma = run.sigma(dense, z);
        near("s_z", x.response.residual, sigma,
             number<Binary64>(member(written, "residual").string_value()));
        const R dz = solution_error(want.inverse_norm, sigma, s, x.response.largest_multiplier);
        for (Index i = 0; i < size; ++i)
            shares_.at_most("z", R(z(i) - want.z[at(i)]), dz, name);
        for (std::size_t set = 0; set < 2; ++set)
            shares_.matrices("D", x.relaxed_ao[set], want.relaxed[set],
                             budget.matrix(s.relaxed[set], w.relaxed[set], dz), R(1), name);
        shares_.matrices("Omega", x.energy_weighted, want.energy_weighted,
                         budget.matrix(s.energy_weighted, w.energy_weighted, dz), R(1), name);
        shares_.matrices(
            "Omega_c", x.energy_weighted_correlation, want.energy_weighted_correlation,
            budget.matrix(s.energy_weighted_correlation, w.energy_weighted_correlation, dz), R(1),
            name);
        if (x.truncation) {
            shares_.matrices("M", *x.truncation, want.truncation,
                             budget.matrix(s.truncation, w.truncation, dz), R(1), name);
            shares_.matrices("M_c", *x.truncation_correlation, want.truncation_correlation,
                             budget.matrix(s.truncation_correlation, w.truncation_correlation, dz),
                             R(1), name);
        }
        shares_.at_most("E_rc-E_raw", R(x.energy_correction - want.correction),
                        budget.element(s.correction, w.correction, dz), name);
        // The sum of the magnitudes, from the numbers of the file; the same budget, since an
        // absolute value changes by no more than its argument.
        {
            R sizes(0), sum(0);
            for (Index i = 0; i < size; ++i) {
                const R term = R(2) * want.z[at(i)] * want.conditions[at(i)];
                sum += term;
                sizes += math::abs(term);
            }
            const R limit = budget.element(s.correction, w.correction, dz);
            shares_.at_most("sum of magnitudes", R(x.correction_magnitude - sizes), limit, name);
            // One model has eight unknowns and terms of both signs, so that zero, |E_rc-E_raw| and
            // a part of the terms are other numbers. Its budget is too wide in binary32.
            check(m.name != "rohf-residual" || std::same_as<R, Binary32> ||
                      (size == 8 && sizes - math::abs(sum) > R(4) * limit),
                  name + ": terms of one sign");
        }

        Vector<R> rest(size);
        equation.apply(z, rest);
        for (Index i = 0; i < size; ++i)
            rest(i) = equation.right_hand_side()(i) - rest(i);
        // The scales with an index of the orbitals of a spin are those of the run: the file has
        // them for one order of the columns.
        const ScaleSet of_run = own.scales(narrowed(z));
        common_relations(shares_, orbitals, densities, equation, x, run.generalized, z, rest, dense,
                         of_run, R(R(2) * sigma), "X-X^T", name);
        stopped(equation, dense, own, name);
        // What follows does not depend on the sums or on the order of the columns.
        if (compensated || &m != original_)
            return;
        // The relation holds for every vector: here the residual is of the size of y - A v.
        {
            const Vector<R> v = vector(want.vectors[0]);
            Vector<R> off(size);
            equation.apply(v, off);
            for (Index i = 0; i < size; ++i)
                off(i) = equation.right_hand_side()(i) - off(i);
            std::vector<Matrix<R>> generalized;
            const RelaxedDensities<R> any = equation.relax(v, off, false, &generalized);
            common_relations(shares_, orbitals, densities, equation, any, generalized, v, off,
                             dense, own.scales(narrowed(v)), std::nullopt, "X-X^T, any vector",
                             name);
        }
        other_floors(orbitals, densities, problem, m.options, want, s, dense, name);
    }

    // Both products of the file, and the bilinear form, which is zero for f^ at a residual too and
    // would be RSP-EQ-117 for the physical Fock matrices.
    void products(const Equation<R>& equation, const Reference<R>& want,
                  const CommonDense<G>& dense, const JsonValue& written, const std::string& name) {
        std::array<Vector<R>, 2> image;
        std::array<std::vector<Binary64>, 2> scale;
        for (std::size_t i = 0; i < 2; ++i) {
            scale[i] = numbers<Binary64>(member(written, "product").elements().at(i));
            image[i] = product(equation, want.vectors[i], want.products[i], scale[i], name);
        }
        std::array<std::vector<T>, 2> exact, physical;
        for (std::size_t i = 0; i < 2; ++i) {
            exact[i] = guards(vector(want.vectors[i]));
            physical[i] = dense.product(exact[i], dense.fock);
        }
        T form(0), other(0);
        R limit(0);
        for (Index i = 0; i < equation.size(); ++i) {
            const R &v = want.vectors[0][at(i)], &u = want.vectors[1][at(i)];
            form += exact[0][at(i)] * T(convert<G>(image[1](i))) -
                    exact[1][at(i)] * T(convert<G>(image[0](i)));
            other += exact[0][at(i)] * physical[1][at(i)] - exact[1][at(i)] * physical[0][at(i)];
            limit += scalar_traits<R>::epsilon() * (math::abs(v) * convert<R>(scale[1][at(i)]) +
                                                    math::abs(u) * convert<R>(scale[0][at(i)]));
        }
        shares_.at_most("bilinear", convert<R>(form.rounded()), limit, name);
        shares_.at_most("bilinear, physical f",
                        R(convert<R>(other.rounded()) - want.missing_symmetry), limit, name);
    }
    Vector<R> product(const Equation<R>& equation, const std::vector<R>& v,
                      const std::vector<R>& want, const std::vector<Binary64>& scale,
                      const std::string& name) {
        const Vector<R> given = vector(v);
        Vector<R> image(given.size());
        equation.apply(given, image);
        for (Index i = 0; i < image.size(); ++i)
            shares_.at_most("A v", R(image(i) - want[at(i)]),
                            R(scalar_traits<R>::epsilon() * convert<R>(scale[at(i)])), name);
        return image;
    }

    // Shapes, exact symmetry, zeros that are exact, options that were applied.
    static void shapes(const Model<R>& m, const RelaxedDensities<R>& x, const std::string& name) {
        const bool dropped = m.n < m.k;
        check(!x.spin_summed && x.relaxed.size() == 2 && x.relaxed_ao.size() == 2 &&
                  x.truncation.has_value() == dropped &&
                  x.truncation_correlation.has_value() == dropped && !x.measured.species_relaxed &&
                  !x.measured.species_energy_weighted && x.measured.spin_asymmetry,
              name + ": form of the result");
        check(x.response.threshold == default_response_options<R>().threshold &&
                  x.response.residual <= x.response.threshold &&
                  x.response.iterations <= m.options.max_iterations,
              name + ": threshold");
        const auto symmetric = [&](const Matrix<R>& a, Index size) {
            check(a.rows() == size && a.columns() == size, name + ": shape of a matrix");
            for (Index q = 0; q < size; ++q)
                for (Index p = 0; p < q; ++p)
                    check(a(p, q) == a(q, p), name + ": a matrix is not symmetric");
        };
        for (std::size_t set = 0; set < 2; ++set) {
            symmetric(x.relaxed[set], m.n);
            symmetric(x.relaxed_ao[set], m.k);
            for (const Index a : m.spins[set].frozen)
                for (const Index b : m.spins[set].frozen)
                    check(x.relaxed[set](a, b) == R(0), name + ": D between frozen orbitals");
        }
        symmetric(x.energy_weighted, m.k);
        symmetric(x.energy_weighted_correlation, m.k);
    }

    // No test demands that a direction of negative curvature is seen; one that is reported exists.
    void observations(const Model<R>& m, const RelaxedDensities<R>& x, const std::string& name) {
        const Index negative = integer(member(member(m.json, "response"), "negative_eigenvalues"));
        check(!x.response.negative_curvature || negative > 0,
              name + ": negative curvature of a positive matrix");
        std::size_t count = 0;
        if (x.response.negative_curvature)
            check(x.warnings.at(count++) == negative_curvature_warning, name + ": first warning");
        if (x.response.near_singular)
            check(x.warnings.at(count++) == near_singular_warning, name + ": second warning");
        check(x.warnings.size() == count, name + ": warnings");
        seen_["negative curvature"] += x.response.negative_curvature;
        seen_["indefinite"] += negative > 0;
    }

    // s_z against sigma for a run that ends at its iteration limit, with the scale at its own z.
    void stopped(const Equation<R>& equation, const CommonDense<G>& dense, const Propagation& own,
                 const std::string& name) {
        const auto found = linalg::solve_symmetric<R>(
            {[&](auto v, auto image) { equation.apply(v, image); },
             [&](auto v, auto image) { equation.precondition(v, image); }},
            equation.right_hand_side(), {default_response_options<R>().threshold, 2, R(0)});
        const R sigma = convert<R>(dense
                                       .residual(equation.right_hand_side(), guards(found.solution),
                                                 CommonRun<R>::projected(equation))
                                       .rounded());
        shares_.at_most(
            "s_z, stopped", R(found.residual - sigma),
            R(scalar_traits<R>::epsilon() * convert<R>(own.residual(narrowed(found.solution)))),
            name);
    }

    // The solution does not depend on the floor of the preconditioner.
    void other_floors(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
                      const scf::ScfProblem<R>& problem, const ResponseOptions<R>& options,
                      const Reference<R>& want, const ScaleSet& s, const CommonDense<G>& dense,
                      const std::string& name) {
        for (const R& floor : {R(R(1) / R(100)), R(4)}) {
            const Equation<R> equation(orbitals, densities, problem, options.compensated, floor);
            const auto found = CommonRun<R>::solve(equation, options, orbitals.orbital_gradient);
            check(found.outcome == linalg::SolverOutcome::solved, name + ": another floor");
            const R sigma =
                convert<R>(dense
                               .residual(equation.right_hand_side(), guards(found.solution),
                                         CommonRun<R>::projected(equation))
                               .rounded());
            const R dz = solution_error(want.inverse_norm, sigma, s, found.largest_element);
            for (Index i = 0; i < equation.size(); ++i)
                shares_.at_most("z, other floor", R(found.solution(i) - want.z[at(i)]), dz, name);
        }
    }

    // Common orbitals turned inside each class: the same determinant and the same orbitals of the
    // spins, another U. z turned back is that of the file, D and Omega are the same.
    void turned(const JsonValue& json, const Reference<R>& want) {
        Model<R> m(json);
        const Index c = m.common.closed, o = c + m.common.open;
        if (want.z.empty())
            return;
        // Quarter turns by 3/5 and 4/5 of neighbours in one class, all of them one after another.
        Matrix<R> turn(m.n, m.n);
        for (Index p = 0; p < m.n; ++p)
            turn(p, p) = R(1);
        const R cs = R(3) / R(5), sn = R(4) / R(5);
        for (Index p = 0; p + 1 < m.n; ++p) {
            if (p + 1 == c || p + 1 == o)
                continue;
            for (Index r = 0; r < m.n; ++r) {
                const R a = turn(r, p), b = turn(r, p + 1);
                turn(r, p) = cs * a + sn * b;
                turn(r, p + 1) = cs * b - sn * a;
            }
        }
        m.common.c = sums(m.common.c, turn);
        const Matrix<R> back = posthf::test::transposed(turn);
        for (auto& s : m.spins)
            s.rotation = sums(back, s.rotation);
        const auto orbitals = m.orbitals();
        const auto densities = m.densities();
        const auto problem = m.problem();
        const std::string name = m.name + ", turned";
        const RelaxedDensities<R> x = m.run();
        const CommonRun<R> run(orbitals, densities, problem, m.n < m.k, m.options, x, name);
        const CommonDense<G> dense(orbitals, densities, problem);
        const Propagation own(orbitals, densities, problem, math::convert<Binary64>(m.condition),
                              epsilon64<R>());
        const Vector<R>& z = run.z();
        const ScaleSet scale = own.scales(narrowed(z)), factor = own.factors(narrowed(z));
        const R sigma = run.sigma(dense, z);
        const R dz = solution_error(convert<R>(row_norm(inverted(dense.matrix)).rounded()), sigma,
                                    scale, x.response.largest_multiplier);
        // Z = R Z' R^T, element by element; an error of Z' is carried by |R| on both sides.
        Matrix<R> spread(m.n, m.n), sizes = posthf::test::magnitudes(turn);
        for (Index i = 0; i < dense.size(); ++i) {
            const auto& [r, p, spins] = dense.at(i);
            spread(r, p) = z(i);
        }
        const Matrix<R> found = sums(sums(turn, spread), back);
        for (Index i = 0; i < dense.size(); ++i) {
            const auto& [r, p, spins] = dense.at(i);
            R rows(0), columns(0);
            for (Index q = 0; q < m.n; ++q) {
                rows += sizes(r, q);
                columns += sizes(p, q);
            }
            shares_.at_most("z, turned", R(found(r, p) - want.z[at(i)]), R(rows * columns * dz),
                            name);
        }
        const Budget<R> budget(scale, factor);
        for (std::size_t set = 0; set < 2; ++set)
            shares_.matrices("D, turned", x.relaxed_ao[set], want.relaxed[set],
                             budget.matrix(scale.relaxed[set], factor.relaxed[set], dz), R(1),
                             name);
        shares_.matrices("Omega, turned", x.energy_weighted, want.energy_weighted,
                         budget.matrix(scale.energy_weighted, factor.energy_weighted, dz), R(1),
                         name);
        shares_.at_most("E_rc-E_raw", R(x.energy_correction - want.correction),
                        budget.element(scale.correction, factor.correction, dz), name);
    }

    // D(0) = 0 and Theta = 0 at a residual: Omega is P F P, D and z are exactly zero.
    void no_correlation(const JsonValue& json) {
        Model<R> m(json);
        if (m.stationary)
            return;
        for (auto& s : m.spins) {
            s.correction = Matrix<R>(m.n, m.n);
            s.theta = Matrix<R>(m.k, m.n);
        }
        nothing(m, m.run(), m.name + ", no correlation");
    }
    void nothing(const Model<R>& m, const RelaxedDensities<R>& x, const std::string& name) {
        const auto zero = [&](const Matrix<R>& a) {
            check(same(a, Matrix<R>(a.rows(), a.columns())) ||
                      std::ranges::all_of(std::span(a.data(), at(a.rows() * a.columns())),
                                          [](const R& v) { return v == R(0); }),
                  name + ": a correlation quantity that must be zero");
        };
        for (const auto& d : x.relaxed)
            zero(d);
        zero(x.energy_weighted_correlation);
        check(x.energy_correction == R(0) && x.response.iterations == 0 &&
                  x.response.residual_checks == 0 && x.response.residual == R(0),
              name + ": no solution");
        const Table scale = lower(member(member(m.json, "scales"), "reference"), m.k, true);
        Matrix<R> want(m.k, m.k);
        for (const auto& s : m.spins)
            add(want, sums(s.density, sums(s.fock_ao, s.density)));
        shares_.matrices("Omega, reference", x.energy_weighted, want, wide<R>(scale),
                         scalar_traits<R>::epsilon(), name);
    }

    // A closed shell given as ROHF against the same determinant given as RHF. At a stationary one
    // the results are equal, at a residual they are not, RSP-EQ-120: here the RHF result must miss
    // the reference of ROHF, so that a closed shell handed to RHF would be seen.
    void partner(const JsonValue& json) {
        const JsonValue& name = member(json, "partner");
        if (name.is_null())
            return;
        const Model<R> m(json), other(named(closed_, name.string_value()));
        const RelaxedDensities<R> x = m.run(), y = other.run();
        const std::string what = m.name + " against " + name.string_value();
        // delta z of both runs from their own data.
        const auto orbitals = m.orbitals();
        const auto densities = m.densities();
        const auto problem = m.problem();
        const CommonRun<R> run(orbitals, densities, problem, m.n < m.k, m.options, x, m.name);
        const CommonDense<G> dense(orbitals, densities, problem);
        const auto inverse_norm = [](const JsonValue& of) {
            return number<R>(member(member(of, "response"), "inverse_norm").string_value());
        };
        const auto scales_of = [&](const JsonValue& of) {
            return Budget<R>(
                read_scales(written_scales<R>(of), m.k, m.n, true),
                read_scales(member(member(of, "scales"), "solution"), m.k, m.n, false));
        };
        const Budget<R> a = scales_of(m.json), b = scales_of(other.json);
        const R dz = solution_error(inverse_norm(m.json), run.sigma(dense, run.z()), a.x,
                                    x.response.largest_multiplier);
        const auto o = other.orbitals();
        const auto d = other.densities();
        const auto p = other.problem();
        const Equation<R> equation(o, d, p, false);
        const Dense<G> closed(o, d, p);
        const R dw = solution_error(inverse_norm(other.json),
                                    residual(closed, equation.right_hand_side(), solution(o, y)),
                                    b.x, y.response.largest_multiplier);
        const auto limit = [&](const Table& x1, const Table& w1, const Table& x2, const Table& w2) {
            Matrix<R> sum = a.matrix(x1, w1, dz);
            add(sum, b.matrix(x2, w2, dw));
            return sum;
        };
        Matrix<R> spin_sum = x.relaxed_ao[0].clone(),
                  allowed = limit(a.x.relaxed[0], a.w.relaxed[0], b.x.relaxed[0], b.w.relaxed[0]);
        add(spin_sum, x.relaxed_ao[1]);
        add(allowed, a.matrix(a.x.relaxed[1], a.w.relaxed[1], dz));
        if (!m.stationary) {
            R share(0);
            for (Index q = 0; q < m.k; ++q)
                for (Index r = 0; r < m.k; ++r)
                    share =
                        math::max(share, R(math::abs(R(spin_sum(r, q) - y.relaxed_ao[0](r, q))) /
                                           allowed(r, q)));
            const R shown = math::min(share, parse_decimal<R>("1e30"));
            std::cout << "  " << what << ": D differs by "
                      << format_decimal(math::convert<Binary32>(shown)) << " budgets or more\n";
            check(scalar_traits<R>::precision() == 24 || share > R(1000),
                  what + ": the response of RHF is not told apart");
            return;
        }
        shares_.matrices("ROHF as RHF", spin_sum, y.relaxed_ao[0], allowed, R(1), what + ": D");
        shares_.matrices("ROHF as RHF", x.energy_weighted, y.energy_weighted,
                         limit(a.x.energy_weighted, a.w.energy_weighted, b.x.energy_weighted,
                               b.w.energy_weighted),
                         R(1), what + ": Omega");
        check(x.truncation.has_value() == y.truncation.has_value(), what + ": dropped modes");
        if (x.truncation)
            shares_.matrices("ROHF as RHF", *x.truncation, *y.truncation,
                             limit(a.x.truncation, a.w.truncation, b.x.truncation, b.w.truncation),
                             R(1), what + ": M");
    }

    const JsonValue &file_, &closed_;
    Shares<R> shares_;
    std::map<std::string, int> seen_;
    const Model<R>* original_ = nullptr; // the model as the file has it, while it is compared
};

} // namespace

// Usage: test_rohf_response FIXTURE FIXTURE_OF_PART_B binary|256|512 [PART PARTS]
int main(int argc, char** argv) {
    try {
        check(argc == 4 || argc == 6, "wrong arguments");
        const std::string_view type = argv[3];
        const std::size_t part = argc == 6 ? std::stoul(argv[4]) : 0,
                          parts = argc == 6 ? std::stoul(argv[5]) : 1;
        check(part < parts, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue file = io::read_json_file(argv[1]), closed = io::read_json_file(argv[2]);
        check(member(file, "format").string_value() == "mahoqc-rohf-response-reference" &&
                  member(closed, "format").string_value() == "mahoqc-response-reference",
              "not the fixtures of this test");
        if (type == "binary") {
            if (part == 0)
                own_scales(file);
            Fixture<Binary32>(file, closed).run(part, parts);
            Fixture<Binary64>(file, closed).run(part, parts);
#if defined(MAHOQC_ENABLE_BINARY128)
            Fixture<Binary128>(file, closed).run(part, parts);
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        Fixture<MultiPrecision>(file, closed).run(part, parts);
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

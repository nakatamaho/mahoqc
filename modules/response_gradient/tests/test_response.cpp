// The orbital response of RHF and UHF against the numbers of the independent verifier,
// tools/reference/mp2_gradient_response.py, and on models made by hand: RSP-EQ-002 to RSP-EQ-008,
// RSP-EQ-010, RSP-EQ-011 and RSP-EQ-111. Budgets, cases and limits:
// docs/verification/mp2-gradients.md, "Budgets of part B" and "Tests of the response".
#include "comparison.hpp"
#include "model.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <map>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;

const JsonValue* named(const JsonValue& file, std::string_view name) {
    for (const auto& m : member(file, "models").elements())
        if (member(m, "name").string_value() == name)
            return &m;
    throw std::runtime_error("no model " + std::string(name));
}

// ---- the scales of the file against those of this test ------------------------------------
Table lower(const JsonValue& list, Index n, bool diagonal) {
    const std::vector<Binary64> values = numbers<Binary64>(list);
    Table t(n, n);
    std::size_t next = 0;
    for (Index p = 0; p < n; ++p)
        for (Index q = 0; q < (diagonal ? p + 1 : p); ++q)
            t(p, q) = t(q, p) = values.at(next++);
    check(next == values.size(), "fixture: length of a scale");
    return t;
}
Table full(const JsonValue& list, Index rows) {
    const Matrix<Binary64> m = columns<Binary64>(list, rows);
    return table<Binary64>(m);
}

ScaleSet read_scales(const JsonValue& x, Index k, Index n, bool data) {
    ScaleSet s;
    if (data) {
        s.core_multipliers = numbers<Binary64>(member(x, "core_multipliers"));
        s.right_hand_side = numbers<Binary64>(member(x, "right_hand_side"));
        s.matrix_norm = number<Binary64>(member(x, "matrix_norm").string_value());
    }
    for (const auto& one : member(x, "relaxed").elements())
        s.relaxed.push_back(lower(one, k, true));
    for (const auto& one : member(x, "asymmetry").elements())
        s.asymmetry.push_back(lower(one, n, false));
    s.energy_weighted = lower(member(x, "energy_weighted"), k, true);
    s.energy_weighted_correlation = lower(member(x, "energy_weighted_correlation"), k, true);
    s.truncation = full(member(x, "truncation"), k);
    s.truncation_correlation = full(member(x, "truncation_correlation"), k);
    s.correction = number<Binary64>(member(x, "residual_correction").string_value());
    return s;
}

// One set of numbers is six digits long; both programs round in binary64.
class SixDigits {
  public:
    explicit SixDigits(std::string where) : where_(std::move(where)) {}
    void number(Real64 own, Real64 file, Real64 largest) {
        ++count_;
        check(math::abs(own - file) <= relative_ * math::abs(file) + share_ * largest + tiny_,
              where_ + ": a scale " + format_decimal(own) + " in place of " + format_decimal(file));
    }
    void list(const std::vector<Binary64>& own, const std::vector<Binary64>& file) {
        check(own.size() == file.size(), where_ + ": length of a scale");
        Real64 largest = 0;
        for (const Real64 x : file)
            largest = std::max(largest, x);
        for (std::size_t i = 0; i < own.size(); ++i)
            number(own[i], file[i], largest);
    }
    void lower(const Table& own, const Table& file, bool diagonal) {
        std::vector<Binary64> a, b;
        for (Index p = 0; p < own.rows; ++p)
            for (Index q = 0; q < (diagonal ? p + 1 : p); ++q) {
                a.push_back(own(p, q));
                b.push_back(file(p, q));
            }
        list(a, b);
    }
    void sets(const ScaleSet& own, const ScaleSet& file, bool data) {
        if (data) {
            list(own.core_multipliers, file.core_multipliers);
            list(own.right_hand_side, file.right_hand_side);
            number(own.matrix_norm, file.matrix_norm, 0);
        }
        check(own.relaxed.size() == file.relaxed.size() &&
                  own.asymmetry.size() == file.asymmetry.size(),
              where_ + ": sets of a scale");
        for (std::size_t s = 0; s < own.relaxed.size(); ++s) {
            lower(own.relaxed[s], file.relaxed[s], true);
            lower(own.asymmetry[s], file.asymmetry[s], false);
        }
        lower(own.energy_weighted, file.energy_weighted, true);
        lower(own.energy_weighted_correlation, file.energy_weighted_correlation, true);
        list(own.truncation.values, file.truncation.values);
        list(own.truncation_correlation.values, file.truncation_correlation.values);
        number(own.correction, file.correction, 0);
    }
    int count() const { return count_; }

  private:
    std::string where_;
    int count_ = 0;
    Real64 relative_ = parse_decimal<Binary64>("6e-6"), share_ = parse_decimal<Binary64>("1e-9"),
           tiny_ = parse_decimal<Binary64>("1e-30");
};

// The scales that this test forms for molecules, on every model of the file.
void own_scales(const JsonValue& file) {
    int count = 0;
    for (const auto& json : member(file, "models").elements()) {
        const Model<Binary64> m(json);
        const JsonValue& scales = member(json, "scales");
        for (const bool narrow : {true, false}) {
            const Real64 e = narrow ? math::integer_power(Real64(Real64(1) / 2), Index(23))
                                    : math::integer_power(Real64(Real64(1) / 2), Index(52));
            const JsonValue& written = member(scales, narrow ? "binary32" : "wider");
            const Propagation own(m.orbitals(), m.densities(), m.problem(), m.condition, e);
            SixDigits six(m.name + (narrow ? ", binary32" : ", wider"));
            six.lower(own.reference(), lower(member(scales, "reference"), m.k, true), true);
            check((own.gap() && own.usable()) == !written.is_null(), m.name + ": scales or none");
            if (!written.is_null()) {
                const std::vector<Binary64> z =
                    numbers<Binary64>(member(member(json, "response"), "solution"));
                std::vector<Binary64> v;
                for (const Index x : integers(member(member(json, "response"), "vector")))
                    v.push_back(static_cast<Binary64>(x));
                six.sets(own.scales(z), read_scales(written, m.k, m.n, true), true);
                six.sets(own.factors(z), read_scales(member(scales, "solution"), m.k, m.n, false),
                         false);
                six.list(own.product(v), numbers<Binary64>(member(written, "product")));
                six.number(own.residual(z),
                           number<Binary64>(member(written, "residual").string_value()), 0);
            }
            count += six.count();
        }
    }
    std::cout << count << " scales of this test agree with those of the file\n";
}

// ---- the fixture --------------------------------------------------------------------------

// D, Omega, M and the correction of a run in the form in which they are compared.
template <RealScalar R> struct Results {
    std::vector<Matrix<R>> relaxed_ao;
    Matrix<R> energy_weighted, energy_weighted_correlation, truncation, truncation_correlation;
    R correction;
};

template <RealScalar R> struct Reference {
    std::vector<Matrix<R>> relaxed, asymmetry;
    Matrix<R> energy_weighted, energy_weighted_correlation, truncation, truncation_correlation;
    std::vector<R> z, y, product;
    Matrix<R> matrix;
    R correction, inverse_norm;
    std::vector<std::array<Index, 2>> pairs; // m, i with their set
    std::vector<std::size_t> pair_sets;
    std::vector<R> multipliers;

    explicit Reference(const Model<R>& m) {
        const JsonValue& json = m.json;
        const JsonValue& response = member(json, "response");
        z = numbers<R>(member(response, "solution"));
        y = numbers<R>(member(response, "right_hand_side"));
        product = numbers<R>(member(response, "product"));
        matrix = triangle<R>(member(response, "matrix"), std::ssize(z));
        inverse_norm = number<R>(member(response, "inverse_norm").string_value());
        correction =
            number<R>(member(member(json, "energies"), "residual_correction").string_value());
        energy_weighted = triangle<R>(member(json, "energy_weighted"), m.k);
        truncation = columns<R>(member(json, "truncation"), m.k);
        energy_weighted_correlation = energy_weighted.clone();
        truncation_correlation = truncation.clone();
        std::size_t set = 0;
        for (const auto& spin : member(json, "spins").elements()) {
            relaxed.push_back(triangle<R>(member(spin, "relaxed"), m.k));
            const JsonValue& other = member(spin, "asymmetry");
            asymmetry.push_back(other.is_null() ? Matrix<R>(m.n, m.n)
                                                : triangle<R>(other, m.n, -1));
            for (const auto& x : member(spin, "core_multipliers").elements()) {
                pairs.push_back({integer(x.elements().at(0)), integer(x.elements().at(1))});
                pair_sets.push_back(set);
                multipliers.push_back(number<R>(x.elements().at(2).string_value()));
            }
            // Without the reference part, by sums of this test.
            const SpinData<R>& s = m.spins[set];
            const R spins(m.spin_summed ? 2 : 1);
            const Matrix<R> fp = sums(s.fock_ao, s.density), pfp = sums(s.density, fp);
            for (Index q = 0; q < m.k; ++q)
                for (Index p = 0; p < m.k; ++p) {
                    energy_weighted_correlation(p, q) -= spins * pfp(p, q);
                    truncation_correlation(p, q) -= R(2) * spins * fp(p, q);
                }
            ++set;
        }
        // The rounded difference is not zero where the exact one is: no D(0) and no Theta.
        const auto empty = [](const Matrix<R>& a) {
            return same(a, Matrix<R>(a.rows(), a.columns()));
        };
        if (std::ranges::all_of(
                m.spins, [&](const auto& s) { return empty(s.correction) && empty(s.theta); })) {
            energy_weighted_correlation = Matrix<R>(m.k, m.k);
            truncation_correlation = Matrix<R>(m.k, m.k);
        }
    }
};

template <RealScalar R> std::vector<Binary64> narrow(const std::vector<R>& from) {
    std::vector<Binary64> out;
    for (const R& x : from)
        out.push_back(math::convert<Binary64>(x));
    return out;
}

// The observation is compared with the exact signs in one direction only: a direction of negative
// curvature that is not visited is not reported. The warnings are those of the flags.
template <RealScalar R>
void observations(const Model<R>& m, const RelaxedDensities<R>& x,
                  std::map<std::string, int>& seen) {
    const Index negative = integer(member(member(m.json, "response"), "negative_eigenvalues"));
    check(!x.response.negative_curvature || negative > 0,
          m.name + ": negative curvature of a positive matrix");
    std::size_t count = 0;
    if (x.response.negative_curvature)
        check(x.warnings.at(count++) == negative_curvature_warning, m.name + ": first warning");
    if (x.response.near_singular)
        check(x.warnings.at(count++) == near_singular_warning, m.name + ": second warning");
    check(x.warnings.size() == count, m.name + ": warnings");
    seen["negative curvature"] += x.response.negative_curvature;
    seen["indefinite"] += negative > 0;
}

template <RealScalar R> class Fixture {
  public:
    explicit Fixture(const JsonValue& file) : file_(file) {}

    // One of `parts` parts of the models, for the time of one test; the pairs are in part 0.
    void run(std::size_t part, std::size_t parts) {
        const auto& models = member(file_, "models").elements();
        for (std::size_t i = part; i < models.size(); i += parts)
            model(models[i]);
        check(parts > 1 || seen_["negative curvature"] > 0,
              "no indefinite model gave the observation");
        if (part == 0) {
            pairs();
            no_correlation();
        }
        shares_.print("fixture");
        std::cout << "  indefinite " << seen_["indefinite"] << ", negative curvature observed "
                  << seen_["negative curvature"] << '\n';
    }

  private:
    void model(const JsonValue& json) {
        Model<R> m(json);
        const Reference<R> want(m);
        const Dense<Guard<R>> dense(m.orbitals(), m.densities(), m.problem());
        for (const bool compensated : {false, true}) {
            m.options.compensated = compensated;
            model(m, want, dense);
        }
    }
    void model(const Model<R>& m, const Reference<R>& want, const Dense<Guard<R>>& dense) {
        const bool compensated = m.options.compensated;
        const JsonValue& json = m.json;
        const RelaxedDensities<R> x = m.run();
        const auto orbitals = m.orbitals();
        const auto densities = m.densities();
        const auto problem = m.problem();
        const Equation<R> equation(orbitals, densities, problem, compensated);
        const Index size = std::ssize(want.z);
        check(equation.size() == size, m.name + ": unknowns");
        shapes(m, x);
        observations(m, x, seen_);
        const Vector<R> z = solution(orbitals, x);
        // The parts of the module; they are what the public call does. X comes with them.
        std::vector<Matrix<R>> whole;
        const RelaxedDensities<R> again = equation.relax(z, Vector<R>(z.size()), m.n < m.k, &whole);
        consistent(m, again, z, x);
        reported(shares_, orbitals, densities, problem, compensated, x, whole, m.name);
        const JsonValue& scales = member(json, "scales");
        const JsonValue& written =
            member(scales, scalar_traits<R>::precision() == 24 ? "binary32" : "wider");
        if (written.is_null()) {
            nothing(m, x);
            return;
        }
        const ScaleSet s = read_scales(written, m.k, m.n, true),
                       w = read_scales(member(scales, "solution"), m.k, m.n, false);
        const Budget<R> budget(s, w);
        const std::string& name = m.name;

        // D_mi, y, A v and A itself. The scales are in units of e.
        const R e = scalar_traits<R>::epsilon();
        for (std::size_t i = 0; i < want.pairs.size(); ++i) {
            const auto [core, active] = want.pairs[i];
            const Matrix<R>& d = x.relaxed[want.pair_sets[i]];
            check(d(core, active) == d(active, core), name + ": D_mi is not symmetric");
            shares_.at_most("D_mi", R(d(core, active) - want.multipliers[i]),
                            R(e * R(convert<R>(s.core_multipliers[i]))), name);
        }
        const Vector<R>& y = equation.right_hand_side();
        for (Index i = 0; i < size; ++i)
            shares_.at_most("y", R(y(i) - want.y[at(i)]),
                            R(e * convert<R>(s.right_hand_side[at(i)])), name);
        std::vector<R> v;
        for (const Index i : integers(member(member(json, "response"), "vector")))
            v.push_back(math::from_integer<R>(i));
        product(equation, v, want.product, numbers<Binary64>(member(written, "product")), name);
        const Propagation own(orbitals, densities, problem, math::convert<Binary64>(m.condition),
                              epsilon64<R>());
        for (Index c = 0; c < size; ++c) {
            std::vector<R> unit(at(size)), column;
            std::vector<Binary64> narrow_unit(at(size));
            unit[at(c)] = R(1);
            narrow_unit[at(c)] = 1;
            for (Index r = 0; r < size; ++r)
                column.push_back(want.matrix(r, c));
            product(equation, unit, column, own.product(narrow_unit), name);
        }

        // z, and everything that contains it.
        const R sigma = residual(dense, y, z);
        shares_.at_most(
            "s_z", R(x.response.residual - sigma),
            R(e * convert<R>(number<Binary64>(member(written, "residual").string_value()))), name);
        const R dz = want.inverse_norm *
                     (sigma + e * (R(convert<R>(largest(s.right_hand_side))) +
                                   convert<R>(s.matrix_norm) * x.response.largest_multiplier));
        for (Index i = 0; i < size; ++i)
            shares_.at_most("z", R(z(i) - want.z[at(i)]), dz, name);
        for (std::size_t set = 0; set < x.relaxed.size(); ++set) {
            shares_.matrices("D", x.relaxed_ao[set], want.relaxed[set],
                             budget.matrix(s.relaxed[set], w.relaxed[set], dz), R(1), name);
            const Matrix<R> found = asymmetry(whole[set]);
            Matrix<R> limit = budget.matrix(s.asymmetry[set], w.asymmetry[set], dz);
            const Index o = m.spins[set].occupied;
            for (Index q = 0; q < m.n; ++q)
                for (Index p = 0; p < m.n; ++p)
                    if ((p < o) != (q < o))
                        limit(p, q) += R(2) * sigma;
            shares_.matrices("X-X^T", found, want.asymmetry[set], limit, R(1), name);
        }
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
        stopped(equation, dense, own, name);
    }

    // Shapes, exact symmetry, zeros that are exact, options that were applied.
    static void shapes(const Model<R>& m, const RelaxedDensities<R>& x) {
        const bool dropped = m.n < m.k;
        check(x.spin_summed == m.spin_summed && x.relaxed.size() == m.spins.size() &&
                  x.relaxed_ao.size() == m.spins.size() && x.truncation.has_value() == dropped &&
                  x.truncation_correlation.has_value() == dropped && !x.measured.species_relaxed &&
                  !x.measured.species_energy_weighted,
              m.name + ": form of the result");
        check(x.response.threshold == default_response_options<R>().threshold &&
                  x.response.residual <= x.response.threshold &&
                  x.response.iterations <= m.options.max_iterations,
              m.name + ": threshold");
        const auto symmetric = [&](const Matrix<R>& a, Index size) {
            check(a.rows() == size && a.columns() == size, m.name + ": shape of a matrix");
            for (Index q = 0; q < size; ++q)
                for (Index p = 0; p < q; ++p)
                    check(a(p, q) == a(q, p), m.name + ": a matrix is not symmetric");
        };
        for (std::size_t set = 0; set < x.relaxed.size(); ++set) {
            symmetric(x.relaxed[set], m.n);
            symmetric(x.relaxed_ao[set], m.k);
            for (const Index a : m.spins[set].frozen)
                for (const Index b : m.spins[set].frozen)
                    check(x.relaxed[set](a, b) == R(0), m.name + ": D between frozen orbitals");
        }
        symmetric(x.energy_weighted, m.k);
        symmetric(x.energy_weighted_correlation, m.k);
    }

    static void consistent(const Model<R>& m, const RelaxedDensities<R>& again, const Vector<R>& z,
                           const RelaxedDensities<R>& x) {
        for (std::size_t set = 0; set < x.relaxed.size(); ++set)
            check(same(x.relaxed[set], again.relaxed[set]) &&
                      same(x.relaxed_ao[set], again.relaxed_ao[set]),
                  m.name + ": D of the parts");
        check(same(x.energy_weighted, again.energy_weighted) &&
                  x.energy_correction == again.energy_correction,
              m.name + ": Omega of the parts");
        // The sum of the correlation part and P F P, in the order of the module.
        for (Index q = 0; x.truncation && q < m.k; ++q)
            for (Index p = 0; p < m.k; ++p)
                check((*x.truncation)(p, q) == (*again.truncation)(p, q),
                      m.name + ": M of the parts");
        R worst(0);
        for (Index i = 0; i < z.size(); ++i)
            worst = math::max(worst, R(math::abs(z(i))));
        check(x.response.largest_multiplier == worst, m.name + ": largest multiplier");
    }

    void product(const Equation<R>& equation, const std::vector<R>& v, const std::vector<R>& want,
                 const std::vector<Binary64>& scale, const std::string& name) {
        const Vector<R> given = vector(v);
        Vector<R> image(given.size());
        equation.apply(given, image);
        for (Index i = 0; i < image.size(); ++i)
            shares_.at_most("A v", R(image(i) - want[at(i)]),
                            R(scalar_traits<R>::epsilon() * convert<R>(scale[at(i)])), name);
    }

    // s_z against sigma for a run that ends at its iteration limit, with the scale at its own z.
    void stopped(const Equation<R>& equation, const Dense<Guard<R>>& dense, const Propagation& own,
                 const std::string& name) {
        if (equation.size() == 0)
            return;
        const auto found = linalg::solve_symmetric<R>(
            {[&](auto v, auto image) { equation.apply(v, image); },
             [&](auto v, auto image) { equation.precondition(v, image); }},
            equation.right_hand_side(), {default_response_options<R>().threshold, 2, R(0)});
        std::vector<Binary64> z;
        for (Index i = 0; i < equation.size(); ++i)
            z.push_back(math::convert<Binary64>(found.solution(i)));
        const R sigma = residual(dense, equation.right_hand_side(), found.solution);
        shares_.at_most("s_z, stopped", R(found.residual - sigma),
                        R(scalar_traits<R>::epsilon() * convert<R>(own.residual(z))), name);
    }

    // Without a gap in any spin, exactly zero.
    void nothing(const Model<R>& m, const RelaxedDensities<R>& x) {
        const auto zero = [&](const Matrix<R>& a) {
            for (Index q = 0; q < a.columns(); ++q)
                for (Index p = 0; p < a.rows(); ++p)
                    check(a(p, q) == R(0), m.name + ": a correlation quantity that must be zero");
        };
        for (const auto& d : x.relaxed)
            zero(d);
        zero(x.energy_weighted_correlation);
        check(x.energy_correction == R(0) && x.response.iterations == 0 &&
                  x.response.residual_checks == 0 && x.response.residual == R(0),
              m.name + ": no unknowns");
        reference_part(m, x, m.name);
    }
    void reference_part(const Model<R>& m, const RelaxedDensities<R>& x, const std::string& name) {
        const Table scale = lower(member(member(m.json, "scales"), "reference"), m.k, true);
        Matrix<R> want(m.k, m.k);
        for (const auto& s : m.spins) {
            const Matrix<R> pfp = sums(s.density, sums(s.fock_ao, s.density));
            for (Index q = 0; q < m.k; ++q)
                for (Index p = 0; p < m.k; ++p)
                    want(p, q) += R(m.spin_summed ? 2 : 1) * pfp(p, q);
        }
        shares_.matrices("Omega, reference", x.energy_weighted, want, wide<R>(scale),
                         scalar_traits<R>::epsilon(), name);
    }

    // Two models of the file that belong together.
    void pairs() {
        for (const auto& [first, second] :
             {std::pair{"rhf-2-2", "uhf-closed"}, std::pair{"rhf-residual", "uhf-closed-residual"}})
            closed_shell(first, second);
        for (const auto& [first, second] : {std::pair{"rhf-dropped", "rhf-dropped-other-fock"},
                                            std::pair{"uhf-dropped", "uhf-dropped-other-fock"}})
            other_fock(first, second);
    }
    struct Run {
        Model<R> m;
        RelaxedDensities<R> x;
        Budget<R> budget;
        R dz;
        Run(const JsonValue& file, const char* name)
            : m(*named(file, name)), x(m.run()),
              budget(read_scales(member(member(m.json, "scales"),
                                        scalar_traits<R>::precision() == 24 ? "binary32" : "wider"),
                                 m.k, m.n, true),
                     read_scales(member(member(m.json, "scales"), "solution"), m.k, m.n, false)) {
            const auto orbitals = m.orbitals();
            const auto densities = m.densities();
            const auto problem = m.problem();
            const Equation<R> equation(orbitals, densities, problem, false);
            const Dense<Guard<R>> dense(orbitals, densities, problem);
            const R sigma = residual(dense, equation.right_hand_side(), solution(orbitals, x));
            const R norm =
                number<R>(member(member(m.json, "response"), "inverse_norm").string_value());
            dz = norm *
                 (sigma + scalar_traits<R>::epsilon() *
                              (convert<R>(largest(budget.x.right_hand_side)) +
                               convert<R>(budget.x.matrix_norm) * x.response.largest_multiplier));
        }
        Matrix<R> limit(const Table& x_, const Table& w_) const {
            return budget.matrix(x_, w_, dz);
        }
    };
    void closed_shell(const char* rhf, const char* uhf) {
        const Run a(file_, rhf), b(file_, uhf);
        const std::string name = std::string(rhf) + " against " + uhf;
        Matrix<R> sum = b.x.relaxed_ao[0].clone(),
                  limit = a.limit(a.budget.x.relaxed[0], a.budget.w.relaxed[0]);
        for (std::size_t s = 0; s < 2; ++s)
            add(limit, b.limit(b.budget.x.relaxed[s], b.budget.w.relaxed[s]));
        add(sum, b.x.relaxed_ao[1]);
        shares_.matrices("RHF as UHF", a.x.relaxed_ao[0], sum, limit, R(1), name + ": D");
        both(a, b, "RHF as UHF", name);
        // M is returned with a dropped mode only: asked for from the parts.
        const auto modes = [](const Run& r) {
            const auto orbitals = r.m.orbitals();
            const auto densities = r.m.densities();
            const auto problem = r.m.problem();
            const Equation<R> equation(orbitals, densities, problem, false);
            const Vector<R> z = solution(orbitals, r.x);
            return equation.relax(z, Vector<R>(z.size()), true);
        };
        const auto c = modes(a), d = modes(b);
        Matrix<R> modes_limit = a.limit(a.budget.x.truncation, a.budget.w.truncation);
        add(modes_limit, b.limit(b.budget.x.truncation, b.budget.w.truncation));
        shares_.matrices("RHF as UHF", *c.truncation, *d.truncation, modes_limit, R(1),
                         name + ": M");
    }
    // Omega and the correction within the sum of the two budgets.
    void both(const Run& a, const Run& b, const std::string& kind, const std::string& name) {
        Matrix<R> limit = a.limit(a.budget.x.energy_weighted, a.budget.w.energy_weighted);
        add(limit, b.limit(b.budget.x.energy_weighted, b.budget.w.energy_weighted));
        shares_.matrices(kind, a.x.energy_weighted, b.x.energy_weighted, limit, R(1),
                         name + ": Omega");
        shares_.at_most(kind, R(a.x.energy_correction - b.x.energy_correction),
                        R(a.budget.element(a.budget.x.correction, a.budget.w.correction, a.dz) +
                          b.budget.element(b.budget.x.correction, b.budget.w.correction, b.dz)),
                        name + ": correction");
    }
    // The same f and another F over the functions: M alone knows.
    void other_fock(const char* first, const char* second) {
        const Run a(file_, first), b(file_, second);
        const std::string name = std::string(first) + " against " + second;
        for (std::size_t s = 0; s < a.x.relaxed.size(); ++s) {
            Matrix<R> limit = a.limit(a.budget.x.relaxed[s], a.budget.w.relaxed[s]);
            add(limit, b.limit(b.budget.x.relaxed[s], b.budget.w.relaxed[s]));
            shares_.matrices("other F", a.x.relaxed_ao[s], b.x.relaxed_ao[s], limit, R(1),
                             name + ": D");
        }
        both(a, b, "other F", name);
        R apart(0);
        for (Index q = 0; q < a.m.k; ++q)
            for (Index p = 0; p < a.m.k; ++p)
                apart = math::max(
                    apart, R(math::abs(R((*a.x.truncation)(p, q) - (*b.x.truncation)(p, q)))));
        check(apart > R(1) / R(100), name + ": M does not depend on F over the functions");
    }

    // D(0) = 0 and Theta = 0 at a residual: Omega is P F P, D and z are exactly zero. The
    // comparison with hf_gradient itself is in test_response_energies.cpp.
    void no_correlation() {
        for (const char* name : {"rhf-residual", "uhf-dropped"}) {
            Model<R> m(*named(file_, name));
            check(!m.stationary, m.name + ": not at a residual");
            for (auto& s : m.spins) {
                s.correction = Matrix<R>(m.n, m.n);
                s.theta = Matrix<R>(m.k, m.n);
            }
            nothing(m, m.run());
        }
    }

    const JsonValue& file_;
    posthf::test::Shares<R> shares_;
    std::map<std::string, int> seen_;
};

} // namespace

// Usage: test_response FIXTURE binary|256|512 [PART PARTS]
int main(int argc, char** argv) {
    try {
        check(argc == 3 || argc == 5, "wrong arguments");
        const std::string_view type = argv[2];
        const std::size_t part = argc == 5 ? std::stoul(argv[3]) : 0,
                          parts = argc == 5 ? std::stoul(argv[4]) : 1;
        check(part < parts, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue file = io::read_json_file(argv[1]);
        check(member(file, "format").string_value() == "mahoqc-response-reference",
              "not the fixture of this test");
        if (type == "binary") {
            own_scales(file);
            Fixture<Binary32>(file).run(part, parts);
            Fixture<Binary64>(file).run(part, parts);
#if defined(MAHOQC_ENABLE_BINARY128)
            Fixture<Binary128>(file).run(part, parts);
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        Fixture<MultiPrecision>(file).run(part, parts);
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

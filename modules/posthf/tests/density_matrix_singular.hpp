#ifndef MAHOQC_POSTHF_TESTS_DENSITY_MATRIX_SINGULAR_HPP
#define MAHOQC_POSTHF_TESTS_DENSITY_MATRIX_SINGULAR_HPP

#include "density_matrix_checks.hpp"

#include <iostream>

namespace mahoqc::posthf::test {
// ---- a singular response --------------------------------------------------------------------

// The model `singular`: a UHF determinant whose response matrix has one null vector l, and two
// solutions that differ by a multiple of it. The matrices differ, energies and whole traces do not,
// and the gradient does not for the coordinates for which l^T g_x = 0.
template <RealScalar R> class Singular {
  public:
    explicit Singular(const Files& files)
        : json_(completed(member(files.matrices, "singular"))), c_(json_, json_),
          molecule_(member(json_, "molecule"), number<R>(member(json_, "unit").string_value())),
          matrices_(c_.matrices()) {}

    void run() {
        const JsonValue& answer = member(json_, "response");
        const std::vector<R> null = rt::numbers<R>(member(answer, "null_vector"));
        const R factor = number<R>(member(answer, "factor").string_value());
        const auto mp2 =
            scf_gradient::test::amplitudes_of(json_, c_.reference, KeptAmplitudes::active);
        std::vector<Way> ways;
        for (std::size_t i = 0; i < 2; ++i)
            ways.push_back(from_file(i, mp2));

        // The library from the same determinant. Which solution it finds is its own affair.
        auto own = posthf::detail::densities<R>(c_.reference, c_.problem, KeptAmplitudes::active,
                                                unlimited);
        auto x = response::relaxed_densities<R>(rt::views(c_.reference), rt::views(own), c_.problem,
                                                c_.model.reduction, nullptr,
                                                response::default_response_options<R>());
        ways.push_back(make(std::move(x.relaxed), x.energy_weighted_correlation, own));
        std::cout << scalar_traits<R>::name << " singular response of the library: steps "
                  << x.response.iterations << ", residual " << format_decimal(x.response.residual)
                  << ", observations " << x.response.negative_curvature << x.response.near_singular
                  << '\n';

        // The budgets of the two solutions of the file are those of given numbers. The solution of
        // the run has the error of its residual besides, of which energies and traces are free.
        const R exact = number<R>(member(c_.pair(relaxed), "energy").string_value()),
                trace = number<R>(member(c_.pair(relaxed), "whole_trace").string_value());
        for (const Way& w : ways) {
            shares_.at_most("energy", R(w.values.energy - exact), w.values.checks.back().limit,
                            "singular");
            shares_.at_most("whole trace", R(w.values.whole_trace - trace), w.trace_limit,
                            "singular");
        }
        // The matrices are not unique, elements of the partial traces included.
        const auto apart = [&](const Way& a, const Way& b) -> R {
            R most(0), budgets(0);
            for (Index i = 0; i < a.two.values().size(); ++i)
                most = math::max(most, R(math::abs(R(a.two.values()(i) - b.two.values()(i)))));
            for (const auto& list : a.limits)
                for (const R& l : list)
                    budgets = math::max(budgets, l);
            return R(most / budgets);
        };
        check(apart(ways[0], ways[1]) > R(100), "singular: both solutions have the same matrices");
        const auto traced = [&](const Way& w) {
            return rdm::partial_trace(w.two, rdm::RemovedSpin::alpha).values.clone();
        };
        R partial(0);
        const auto p = traced(ways[0]), q = traced(ways[1]);
        for (Index i = 0; i < p.size(); ++i)
            partial = math::max(partial, R(math::abs(R(p(i) - q(i)))));
        check(partial > R(1) / R(1000), "singular: the partial traces are the same");

        // Forces: the difference of any two solutions is 2 m l^T g_x with m from the matrices.
        const auto multiple = [&](const Way& a, const Way& b) -> R {
            R sum(0), norm(0);
            std::size_t next = 0;
            for (std::size_t s = 0; s < 2; ++s)
                for (Index i = 0; i < c_.model.spins[s].occupied; ++i)
                    for (Index v = c_.model.spins[s].occupied; v < c_.model.n; ++v, ++next) {
                        sum += null.at(next) * (b.d[s](v, i) - a.d[s](v, i));
                        norm += null.at(next) * null.at(next);
                    }
            return sum / norm;
        };
        const R unit = R(64) * whole<R>(c_.model.k) * scalar_traits<R>::epsilon();
        shares_.at_most("factor", R(multiple(ways[0], ways[1]) - factor), unit, "singular");
        const auto& projection = member(json_, "projection").elements();
        int still = 0, moved = 0;
        for (const auto& [a, b] : {std::pair<std::size_t, std::size_t>{0, 1}, {0, 2}}) {
            const R m = multiple(ways[a], ways[b]);
            // The part of a computed D that is no multiple of l moves the force as well.
            const R spread = b == 2 ? rest(ways[a], ways[b], m, null) : R(0);
            for (Index atom = 0; atom < ways[a].total.columns(); ++atom)
                for (Index d = 0; d < 3; ++d) {
                    const std::string& text =
                        projection.at(place(atom)).elements().at(place(d)).string_value();
                    const R along = number<R>(text),
                            difference = ways[b].total(d, atom) - ways[a].total(d, atom);
                    shares_.at_most(
                        "difference of the forces", R(difference - R(2) * m * along),
                        R(ways[a].bound(d, atom) + ways[b].bound(d, atom) + spread * slope_),
                        "singular, " + std::to_string(atom) + " " + std::to_string(d));
                    if (b == 2)
                        continue;
                    (text == "0" ? still : moved) += 1;
                    check(text != "0" || d > 0, "singular: a direction across the axis");
                    check(text == "0" || math::abs(difference) > R(1) / R(100),
                          "singular: the same force for both solutions");
                }
        }
        check(still == 8 && moved == 4, "singular: both kinds of directions");
        shares_.print("singular response");
    }

  private:
    struct Way {
        std::vector<Matrix<R>> d;
        DensityMatrix<R> two;
        std::array<std::vector<R>, 3> limits; // for given matrices
        Mp2OrderTwoValues<R> values;
        R trace_limit{};
        Matrix<R> total, bound; // of the gradient without the nuclear term of the check
    };

    // The members that the readers of the other files expect: modes of a unit overlap and scales.
    static JsonValue completed(const JsonValue& from) {
        const Index k = integer(member(from, "functions"));
        std::string values, vectors;
        for (Index q = 0; q < k; ++q) {
            values += std::string(q == 0 ? "" : ",") + "\"1\"";
            vectors += q == 0 ? "[" : ",[";
            for (Index p = 0; p < k; ++p)
                vectors += std::string(p == 0 ? "" : ",") + (p == q ? "\"1\"" : "\"0\"");
            vectors += "]";
        }
        JsonValue modes =
            io::parse_json("{\"kept\":{\"values\":[" + values + "],\"vectors\":[" + vectors +
                           "]},\"dropped\":{\"values\":[],\"vectors\":[]}}");
        JsonValue molecule = JsonValue::object();
        for (const char* key :
             {"name", "functions", "shells", "shell_nuclei", "charges", "positions", "nuclear",
              "overlap", "kinetic_energy", "attraction", "attraction_centers", "repulsion"})
            molecule.add(key, member(member(from, "molecule"), key));
        molecule.add("nuclear_scale", member(member(from, "molecule"), "nuclear"));
        JsonValue whole = JsonValue::object();
        for (const char* key :
             {"name", "exact", "stationary", "reference", "functions", "orbital_count", "overlap",
              "one_electron", "repulsion", "spins", "energies", "amplitudes", "response", "unit",
              "projection", "solutions", "values", "unrelaxed"})
            whole.add(key, member(from, key));
        whole.add("overlap_modes", std::move(modes));
        whole.add("molecule", std::move(molecule));
        whole.add("relaxed", member(from, "relaxed").elements().at(0));
        whole.add("second", member(from, "relaxed").elements().at(1));
        return whole;
    }

    Way from_file(std::size_t which, const Mp2Densities<R>& t) {
        const JsonValue& solution = member(json_, "solutions").elements().at(which);
        std::vector<Matrix<R>> d = c_.correction();
        const auto& z = member(solution, "solution").elements();
        std::size_t next = 0;
        for (std::size_t s = 0; s < 2; ++s)
            for (Index i = 0; i < c_.model.spins[s].occupied; ++i)
                for (Index a = c_.model.spins[s].occupied; a < c_.model.n; ++a)
                    d[s](a, i) = d[s](i, a) = number<R>(z.at(next++).string_value());
        check(next == z.size(), "singular: number of multipliers");
        Way w =
            make(std::move(d),
                 rt::triangle<R>(member(solution, "energy_weighted_correlation"), c_.model.k), t);
        const FileMatrices<R> want(which == 0 ? c_.pair(relaxed) : member(json_, "second"),
                                   c_.file_values, false);
        for (const Index k : {0, 1, 2})
            for (Index i = 0; i < w.two.block(k).size(); ++i) {
                const R &l = w.limits[place(k)][place(i)], &y = want.two[place(k)][place(i)];
                check(l > R(0) || w.two.block(k)(i) == y, "singular: not exactly equal");
                shares_.at_most("two", R(w.two.block(k)(i) - y), l, "singular");
            }
        const auto one = matrices_.density_one(w.d);
        const GivenScales scale(c_.reference, std::span<const Matrix<R>>(w.d), t.amplitudes,
                                t.kept);
        for (std::size_t s = 0; s < 2; ++s)
            for (Index p = 0; p < c_.model.n; ++p)
                for (Index q = 0; q <= p; ++q)
                    shares_.at_most("one",
                                    R(one.block(s == 0 ? 1 : 0)(lower_place(p, q)) -
                                      want.one[s][place(lower_place(p, q))]),
                                    R(scalar_traits<R>::epsilon() * convert<R>(scale.one(s, p, q))),
                                    "singular");
        const Matrix<R> total =
            scf_gradient::test::term<R>(member(member(solution, "gradient"), "total"));
        for (Index a = 0; a < total.columns(); ++a)
            for (Index x = 0; x < 3; ++x)
                shares_.at_most("gradient", R(w.total(x, a) - total(x, a)), w.bound(x, a),
                                "singular");
        return w;
    }

    // Matrix, checks and gradient for D over the orbitals.
    Way make(std::vector<Matrix<R>> d, const Matrix<R>& omega, const Mp2Densities<R>& t) {
        namespace st = scf_gradient::test;
        namespace seam = scf_gradient::detail;
        const Index k = c_.model.k, n = c_.model.n;
        const R e = scalar_traits<R>::epsilon();
        const GivenScales scale(c_.reference, std::span<const Matrix<R>>(d), t.amplitudes, t.kept);
        auto taken = st::empty_amplitudes(c_.reference, t.kept);
        for (std::size_t b = 0; b < 3; ++b)
            taken.amplitudes[b].values = t.amplitudes[b].values.clone();
        const auto frame = matrices_.rotate_density(d);
        Way w{std::move(d),
              matrices_.density_two(frame, matrices_.rotate_amplitudes(taken)),
              {},
              {},
              {},
              {},
              {}};
        // The scales of energies and traces come from a calculation of the densities.
        const auto own =
            posthf::detail::densities<R>(c_.reference, c_.problem, KeptAmplitudes::none, unlimited);
        auto energies = c_.energies;
        energies.correction = R(0); // a stationary determinant
        w.values = matrices_.check_two(relaxed, w.two, frame, matrices_.limits(own, w.d), energies);
        require_checks<R>(w.values.checks);
        const R unit = R(64) * whole<R>(k) * e;
        every_element(n, [&](Index block, Index i, Index p, Index q, Index r, Index s) {
            const auto [a, b] = spins_of[place(block)];
            const auto element = scale.two(a, b, p, q, r, s);
            w.limits[place(block)].push_back(e * convert<R>(element.scale()));
            if (p == r && q == s)
                w.trace_limit += R(2) * (w.limits[place(block)].back() +
                                         unit * math::abs(w.two.block(block)(i)));
        });

        std::array<Matrix<R>, 2> over;
        seam::SpinDensities<R> densities{c_.model.spins[0].density.clone(),
                                         c_.model.spins[1].density.clone()};
        Matrix<R> density = sum(densities.alpha, densities.beta);
        const scf::SpinFock<R> fock{c_.model.spins[0].fock_ao.clone(),
                                    c_.model.spins[1].fock_ao.clone(), R(0), R(0)};
        st::Given given;
        for (std::size_t s = 0; s < 2; ++s) {
            const Matrix<R>& c = c_.reference.spins[s].coefficients;
            over[s] = product(product(c, w.d[s]), transposed(c));
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < q; ++p)
                    over[s](p, q) = over[s](q, p);
            given.p[s] = table<R>(c_.model.spins[s].density);
            given.f[s] = table<R>(c_.model.spins[s].fock_ao);
            given.d[s] = table<R>(over[s]);
        }
        given.omega_correlation = table<R>(omega);
        given.amplitudes = st::amplitude_sizes(c_.reference, t);
        std::vector<ShellRange> ranges;
        for (const Index size : molecule_.sizes)
            ranges.push_back({ranges.empty() ? 0 : ranges.back().first + ranges.back().size, size});
        PairDensity<R> pairs(c_.reference, t, ranges, unlimited);
        const scf_gradient::PairStream<R> stream{
            molecule_.sizes, [&](Index i) { pairs.begin(i); },
            [&](Index j, std::span<R> block) { pairs.fill(j, block); }};
        const scf_gradient::CorrelationWeights<R> weights{
            over[0], over[1], omega, std::nullopt, &c_.model.reduction, R(0), &stream};
        const auto kind = basis::FunctionKind::cartesian;
        const seam::Determinant<R> determinant{molecule_.molecule,
                                               density,
                                               densities,
                                               fock,
                                               c_.model.reduction,
                                               kind,
                                               R(0),
                                               nullptr,
                                               false};
        const auto source = molecule_.source();
        const auto gradient = seam::contract<R>(
            determinant, source, seam::overlap_gap<R>(c_.model.reduction, kind), &weights);
        const auto sizes =
            st::given_scales<R>(source, molecule_.molecule, given, st::Modes(c_.model.reduction));
        w.total = gradient.total.clone();
        w.bound = Matrix<R>(3, w.total.columns());
        for (const Table& term : sizes)
            for (Index a = 0; a < w.bound.columns(); ++a)
                for (Index x = 0; x < 3; ++x)
                    w.bound(x, a) += e * convert<R>(term(x, a));
        return w;
    }

    // Largest element of D(b) - D(a) that is no multiple of the null vector.
    R rest(const Way& a, const Way& b, const R& m, const std::vector<R>& null) const {
        R most(0);
        std::size_t next = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            const Index o = c_.model.spins[s].occupied;
            for (Index i = 0; i < o; ++i)
                for (Index v = o; v < c_.model.n; ++v)
                    most = math::max(
                        most, R(math::abs(R(b.d[s](v, i) - a.d[s](v, i) - m * null.at(next++)))));
            for (Index q = 0; q < c_.model.n; ++q)
                for (Index p = 0; p < c_.model.n; ++p)
                    if ((p < o) == (q < o))
                        most = math::max(most, R(math::abs(R(b.d[s](p, q) - a.d[s](p, q)))));
        }
        return most;
    }

    JsonValue json_;
    MatrixCase<R> c_;
    scf_gradient::test::FixtureMolecule<R> molecule_;
    Mp2DensityMatrices<R> matrices_;
    // Of a force for one element of D or Omega: the derivative integrals of this model are at most
    // 10 and there are 5^4 of them at a nucleus.
    R slope_ = R(100000);
    Shares<R> shares_;
};
} // namespace mahoqc::posthf::test

#endif

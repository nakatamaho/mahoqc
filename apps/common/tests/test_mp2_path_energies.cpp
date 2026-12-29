// The energies of a path, their correction and the energy scale S against the independent verifier:
// four hydrogens as ROHF cation with singles alone, `path` of orbital-sets.json, at the solution
// and for turned orbitals with a residual by hand, where the terms of the correction have both
// signs. The checks of the reference refuse the turned determinants; the reference is therefore
// made here from the numbers of the file, and the function of the path runs from its plan on.
// Budgets: docs/verification/mp2-gradients.md, "Budgets of the path".
#include "mp2_path_faults.hpp"

#include "exact_decimal.hpp"

#include "gradient_molecule.hpp"
#include "model.hpp"
#include "rohf_comparison.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/linalg/backend_control.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient::test;
using app::test::ExactDecimal;
using app::test::plants;
using posthf::test::Shares;

// Whether the turns are printed, for test_path_turns.py.
bool print_turns = false;

// b(E) in units of the text of the plan.
template <RealScalar R> struct Budgets {
    R one, two, nuclear, singles, correction, raw, corrected, sums;
};

template <RealScalar R> class Path {
  public:
    explicit Path(const JsonValue& path) : path_(path) {
        recipe_ = scf_gradient::test::hydrogens(scf::Method::rohf);
        check(integer(member(path, "charge")) == recipe_.charge &&
                  integer(member(path, "multiplicity")) == recipe_.open + 1 &&
                  number<R>(member(path, "exponent").string_value()) == R(1) / R(20) &&
                  number<R>(member(path, "cutoff").string_value()) ==
                      parse_decimal<R>(recipe_.cutoff),
              "path: another molecule");
    }
    void run(Shares<R>& shares) {
        const auto& points = member(path_, "points").elements();
        check(points.size() == 2, "path: points");
        for (std::size_t at = 0; at < 2; ++at) {
            std::size_t which = 0;
            for (const JsonValue& determinant : member(points[at], "determinants").elements())
                one(shares, points[at], determinant,
                    "point " + std::to_string(at + 1) + ", " +
                        member(determinant, "name").string_value(),
                    " " + std::to_string(at) + " " + std::to_string(which++));
        }
    }

  private:
    using G = Guard<R>;
    using T = Twofold<G>;
    static constexpr Index k = 4, n = 3;

    // U = C^T S C^sigma, exact from the texts, rounded once, and exactly zero between the spaces.
    // test_path_turns.py forms the same elements in fractions and compares what is printed here.
    static Matrix<R> rotation(const JsonValue& common, const JsonValue& spin,
                              const JsonValue& overlap, Index occupied, const std::string& place) {
        const auto text = [](const JsonValue& list, Index i) {
            return ExactDecimal(list.elements().at(at(i)).string_value());
        };
        Matrix<R> u(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                if ((p < occupied) != (q < occupied))
                    continue;
                ExactDecimal sum;
                for (Index a = 0; a < k; ++a)
                    for (Index b = 0; b < k; ++b) {
                        const Index high = std::max(a, b), low = std::min(a, b);
                        sum += text(common.elements().at(at(p)), a) *
                               text(overlap, high * (high + 1) / 2 + low) *
                               text(spin.elements().at(at(q)), b);
                    }
                u(p, q) = parse_decimal<R>(sum.text());
                if (print_turns)
                    std::cout << "turn " << scalar_traits<R>::precision() << place << ' ' << p
                              << ' ' << q << ' ' << format_decimal(u(p, q)) << '\n';
            }
        return u;
    }

    void one(Shares<R>& shares, const JsonValue& point, const JsonValue& determinant,
             const std::string& what, const std::string& label) {
        // ---- what is given, each number rounded once
        const Matrix<R> s = triangle<R>(member(point, "overlap"), k),
                        h = triangle<R>(member(point, "one_electron"), k), zero(k, k);
        std::vector<R> eri(at(k * k * k * k));
        const auto place = [](Index p, Index q, Index r, Index t) -> std::size_t {
            return at(p + k * (q + k * (r + k * t)));
        };
        for (const JsonValue& x : member(point, "repulsion").elements()) {
            const auto& row = x.elements();
            const Index p = integer(row.at(0)), q = integer(row.at(1)), r = integer(row.at(2)),
                        t = integer(row.at(3));
            const R value = number<R>(row.at(4).string_value());
            for (const auto& [a, b] : {std::pair{p, q}, std::pair{q, p}})
                for (const auto& [c, d] : {std::pair{r, t}, std::pair{t, r}})
                    eri[place(a, b, c, d)] = eri[place(c, d, a, b)] = value;
        }
        const R nuclear = number<R>(member(point, "nuclear_repulsion").string_value());
        const scf::ScfProblem<R> problem{s, h, zero, eri, {k, k, k, k}, 2, 1, nuclear};
        scf::Orthogonalization<R> reduction{Matrix<R>(k, n), {}, linalg::Vector<R>(k), {}};
        const JsonValue &kept = member(member(point, "modes"), "kept"),
                        &dropped = member(member(point, "modes"), "dropped");
        reduction.retained = columns<R>(member(kept, "vectors"), k);
        reduction.dropped = columns<R>(member(dropped, "vectors"), k);
        reduction.spectrum(0) = numbers<R>(member(dropped, "values")).at(0);
        for (Index i = 0; i < n; ++i) {
            reduction.spectrum(i + 1) = numbers<R>(member(kept, "values")).at(at(i));
            for (Index m = 0; m < k; ++m)
                reduction.x(m, i) =
                    reduction.retained(m, i) / math::sqrt(reduction.spectrum(i + 1));
        }

        // ---- the sums of the test: P, E_1 and E_2 in this order
        const JsonValue& common = member(determinant, "common_orbitals");
        const auto& spins = member(determinant, "spins").elements();
        std::array<Matrix<R>, 2> density{Matrix<R>(k, k), Matrix<R>(k, k)};
        for (std::size_t spin = 0; spin < 2; ++spin) {
            const Matrix<R> c = columns<R>(member(spins[spin], "orbitals"), k);
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p <= q; ++p) {
                    for (Index i = 0; i < integer(member(spins[spin], "occupied")); ++i)
                        density[spin](p, q) += c(p, i) * c(q, i);
                    density[spin](q, p) = density[spin](p, q);
                }
        }
        const auto fock =
            scf::spin_fock<R>(problem, scf::Method::rohf, density[0], density[1], false);
        R e1(0), e2(0);
        for (std::size_t spin = 0; spin < 2; ++spin)
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p)
                    e1 += density[spin](p, q) * h(p, q);
        const auto part =
            scf::two_electron_part<R>(problem, scf::Method::rohf, density[0], density[1], false);
        for (std::size_t spin = 0; spin < 2; ++spin)
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p)
                    e2 += density[spin](p, q) * (spin == 0 ? part.alpha : part.beta)(p, q) / R(2);

        // ---- the determinant and its reference
        scf::ScfResult<R> result;
        result.one_electron = e1;
        result.two_electron = e2;
        result.nuclear_repulsion = nuclear;
        result.total = e1 + e2 + nuclear;
        result.coefficients = columns<R>(common, k);
        result.density = posthf::test::sum(density[0], density[1]);
        result.overlap_eigenvalues = reduction.spectrum.clone();
        result.orbital_energies = linalg::Vector<R>(n);
        result.n_alpha = 2;
        result.n_beta = 1;
        result.history = {{1, result.total, {}, R(0)}, {2, result.total, R(0), R(0)}};
        result.restricted_open = {density[0].clone(), density[1].clone(), R(0)};
        scf::ScfOptions<R> scf_options = scf::default_options<R>();
        scf_options.method = scf::Method::rohf;
        scf_options.overlap_eigenvalue = number<R>(member(path_, "cutoff").string_value());
        result.cutoff = scf_options.overlap_eigenvalue;
        app::test::reference_by_hand<R>() = [&] {
            posthf::SpinReference<R> out;
            out.method = scf::Method::rohf;
            out.common = {columns<R>(common, k), {}, 1, 1, 1};
            R level(1);
            for (std::size_t spin = 0; spin < 2; ++spin) {
                const JsonValue& given = spins[spin];
                posthf::SpinOrbitals<R> o;
                o.occupied = integer(member(given, "occupied"));
                o.coefficients = columns<R>(member(given, "orbitals"), k);
                o.energies = vector(numbers<R>(member(given, "levels")));
                o.rotation = rotation(common, member(given, "orbitals"), member(point, "overlap"),
                                      o.occupied, label + " " + std::to_string(spin));
                o.fock = Matrix<R>(n, n);
                for (Index p = 0; p < n; ++p) {
                    o.fock(p, p) = o.energies(p);
                    level = math::max(level, R(math::abs(o.energies(p))));
                }
                const auto& coupling = member(given, "coupling").elements();
                for (Index i = 0; i < o.occupied; ++i) {
                    const auto row = numbers<R>(coupling.at(at(i)));
                    for (Index a = o.occupied; a < n; ++a)
                        o.fock(a, i) = o.fock(i, a) = row.at(at(a - o.occupied));
                }
                o.density = density[spin].clone();
                o.fock_ao = (spin == 0 ? fock.alpha : fock.beta).clone();
                o.frozen = integers(member(given, "frozen"));
                for (Index i = 0; i < o.occupied; ++i)
                    if (!std::ranges::binary_search(o.frozen, i))
                        o.active.push_back(i);
                out.spins.push_back(std::move(o));
            }
            auto& measured = out.measured;
            measured.gap = R(8) * math::sqrt(scalar_traits<R>::epsilon()) * level;
            measured.orbital_gradient = scf_options.orbital_gradient;
            measured.metric = scf::metric_limit<R>(result).value();
            measured.open_shell.emplace();
            return out;
        };

        // ---- the function of the path
        scf_gradient::test::Positions<R> where;
        for (const R& z : numbers<R>(member(point, "positions")))
            where.push_back({R(0), R(0), z});
        using Molecules = scf_gradient::test::Point<R>;
        const auto molecule = Molecules::molecule_of(recipe_, where);
        const auto basis = Molecules::basis_of(molecule, recipe_);
        const scf_gradient::GradientProblem<R> gradient{molecule,
                                                        basis,
                                                        recipe_.kind,
                                                        problem,
                                                        result,
                                                        scf::Method::rohf,
                                                        scf_options.overlap_eigenvalue,
                                                        nullptr,
                                                        false};
        auto store = std::make_shared<app::Mp2PathStore<R>>();
        app::Mp2PathOptions<R> options;
        options.run.frozen_core = integer(member(path_, "frozen_count"));
        plants.evaluation = 1;
        const auto got = app::mp2_path_method<R>(options, store)(
            {1, std::nullopt, gradient, scf_options, reduction, nullptr, nullptr, {}});
        const app::Mp2GradientRun<R>& run = *store->run(1);
        const app::Mp2PathRow<R>& row = store->rows().front();

        // ---- the budgets, with the residual of this run
        const R e = scalar_traits<R>::epsilon();
        const auto energy = [&](const char* name) {
            return number<R>(member(member(determinant, "energies"), name).string_value());
        };
        const JsonValue& scales =
            member(member(determinant, "scales"), std::same_as<R, Binary32> ? "binary32" : "wider");
        const auto scale = [&](const JsonValue& from, const char* name) {
            return number<R>(member(from, name).string_value());
        };
        const response_gradient::ResponseOptions<R> response{
            options.run.response_threshold, options.run.response_iterations, false};
        const auto orbitals = app::response_view(run.reference);
        const auto densities = app::response_view(run.densities);
        const CommonRun<R> parts(orbitals, densities, problem, true, response, run.response, what);
        const R sigma = parts.sigma(CommonDense<G>(orbitals, densities, problem), parts.z());
        // The terms before they are summed, and the largest unknown of the file.
        T log(0);
        R most(0);
        bool up = false, down = false;
        const auto& conditions = parts.equation.common()->conditions();
        for (Index x = 0; x < parts.z().size(); ++x) {
            const R term = R(2) * parts.z()(x) * conditions(x);
            log += magnitude(T(convert<G>(term)));
            up = up || term > R(0);
            down = down || term < R(0);
        }
        for (const JsonValue& term : member(determinant, "terms").elements())
            most = math::max(most, R(math::abs(number<R>(term.elements().at(2).string_value()))));
        Budgets<R> b;
        b.one = e * scale(scales, "one_electron");
        b.two = e * scale(scales, "two_electron");
        b.nuclear = e * nuclear;
        b.singles = e * scale(scales, "singles");
        const JsonValue& both = member(determinant, "scales");
        const R solution_error =
            scale(both, "inverse_norm") *
            (sigma + e * (scale(scales, "right_hand_side") + scale(scales, "matrix_norm") * most));
        b.correction = e * scale(scales, "correction") + scale(both, "solution") * solution_error;
        b.sums = R(8) * e * energy("energy_scale");
        b.raw = b.one + b.two + b.nuclear + b.singles + b.sums;
        b.corrected = b.raw + b.correction;

        const auto compare = [&](const char* name, const R& found, const R& budget) {
            shares.at_most(name, R(found - energy(name)), budget, what);
        };
        compare("one_electron", e1, b.one);
        compare("two_electron", e2, b.two);
        compare("singles", run.energy.open_shell->singles, b.singles);
        check(run.energy.same_spin == R(0) && run.energy.opposite_spin == R(0),
              what + ": doubles of two electrons that are not both active");
        compare("correction", row.energy_correction, b.correction);
        compare("term_magnitudes", run.response.correction_magnitude, b.correction);
        compare("raw", row.total, b.raw);
        compare("corrected", got.energy, b.corrected);
        compare("energy_scale", got.energy_scale, b.corrected);
        check(row.scf_total == result.total && got.energy == run.corrected_energy,
              what + ": the energies of the row");
        // S against the magnitudes that were logged: sees sum |2 z g| in place of |sum 2 z g|.
        for (const R& x : {e1, e2, nuclear, run.energy.open_shell->singles})
            log += magnitude(T(convert<G>(x)));
        shares.at_most("scale against the log",
                       convert<R>((T(convert<G>(got.energy_scale)) - log).rounded()), b.sums, what);
        if (member(determinant, "name").string_value() == "turned") {
            check(up && down, what + ": terms of one sign");
            check(R(run.response.correction_magnitude - math::abs(row.energy_correction)) >
                      R(4) * b.sums,
                  what + ": both forms of the scale are the same number");
        }
        app::test::reference_by_hand<R>() = nullptr;
    }

    const JsonValue& path_;
    scf_gradient::test::Recipe recipe_;
};

template <RealScalar R> void run(const JsonValue& file) {
    Shares<R> shares;
    app::test::quotients.molecule = std::string(scalar_traits<R>::name) + " H4+ ROHF by hand";
    Path<R>(member(file, "path")).run(shares);
    shares.print("path of ROHF");
}
} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 3 || (argc == 4 && std::string_view(argv[3]) == "turns"),
              "orbital-sets.json and binary, 256 or 512; turns to print them");
        print_turns = argc == 4;
        const std::string type = argv[2];
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        linalg::set_backend_threads(1);
        const JsonValue file = io::read_json_file(argv[1]);
        if (type == "binary") {
            run<Binary32>(file);
            run<Binary64>(file);
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>(file);
#endif
        } else {
            check(type == "256" || type == "512", "no type " + type);
#if defined(MAHOQC_ENABLE_MPFR)
            run<MultiPrecision>(file);
#else
            check(false, "no type " + type + " in this build");
#endif
        }
        app::test::quotients.print();
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

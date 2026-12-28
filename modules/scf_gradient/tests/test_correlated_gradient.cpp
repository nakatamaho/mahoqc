// The contraction of the MP2 weights with derivative integrals, through the private seam for the
// blocks, against the numbers of the independent verifier, tools/reference/
// mp2_gradient_contraction.py: RSP-EQ-020 to RSP-EQ-027. Budgets and cases:
// docs/verification/mp2-gradients.md, "Budgets of part C" and "Tests of the gradient". No model is
// left out in any type.
#include "contraction_model.hpp"
#include "densities.hpp"
#include "rohf_comparison.hpp"
#include "views.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <limits>

namespace {
using namespace mahoqc;
using namespace mahoqc::scf_gradient;
using namespace mahoqc::scf_gradient::test;
using posthf::KeptAmplitudes;
using posthf::Mp2Densities;
using posthf::PairDensity;
using posthf::ShellRange;
using posthf::SpinReference;
using posthf::test::Shares;
namespace rt = mahoqc::response_gradient::test;
namespace seam = mahoqc::scf_gradient::detail;

constexpr Index unlimited = std::numeric_limits<Index>::max();

std::vector<ShellRange> ranges(const std::vector<Index>& sizes) {
    std::vector<ShellRange> out;
    Index next = 0;
    for (const Index s : sizes) {
        out.push_back({next, s});
        next += s;
    }
    return out;
}

// One model with everything that the contraction is given, from the files.
template <RealScalar R> struct Case {
    const JsonValue& json;
    const FixtureMolecule<R>& molecule;
    rt::Model<R> model;
    SpinReference<R> reference;
    Mp2Densities<R> amplitudes;
    seam::SpinDensities<R> densities;
    Matrix<R> density;
    std::array<Matrix<R>, 2> relaxed;
    Matrix<R> omega, modes;
    bool stream;
    std::array<Matrix<R>, 10> want;
    Matrix<R> want_total;

    Case(const Library<R>& library, const JsonValue& m)
        : json(m), molecule(library.molecule(m)), model(library.source(m)),
          reference(reference_of<R>(model)),
          amplitudes(amplitudes_of(m, reference, KeptAmplitudes::active)),
          stream(!member(m, "pair_density").is_null()) {
        const JsonValue& spins = member(library.source(m), "spins");
        const Index k = model.k;
        const bool closed = model.spin_summed;
        density = Matrix<R>(k, k);
        for (std::size_t s = 0; s < 2; ++s) {
            const std::size_t from = closed ? 0 : s;
            (s == 0 ? densities.alpha : densities.beta) = model.spins[from].density.clone();
            relaxed[s] = triangle<R>(member(spins.elements().at(from), "relaxed"), k);
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p) {
                    density(p, q) += model.spins[from].density(p, q);
                    if (closed)
                        relaxed[s](p, q) /= R(2);
                }
        }
        omega = triangle<R>(member(m, "energy_weighted_correlation"), k);
        const JsonValue& other = member(m, "truncation_correlation");
        check(other.is_null() == (model.n == k), name() + ": a matrix of the dropped modes");
        if (!other.is_null())
            modes = rt::columns<R>(other, k);
        const JsonValue& gradient = member(m, "gradient");
        want[0] = molecule.nuclear.clone();
        std::size_t next = 1;
        for (const char* key : {"one_electron", "two_electron", "overlap", "truncation"})
            want[next++] = term<R>(member(member(gradient, "reference"), key));
        for (const char* key : {"one_electron", "two_electron_separable",
                                "two_electron_nonseparable", "overlap", "truncation"})
            want[next++] = term<R>(member(member(gradient, "correlation"), key));
        want_total = term<R>(member(gradient, "total"));
    }
    Case(const Case&) = delete;
    Case& operator=(const Case&) = delete;

    std::string name() const { return model.name; }
    scf::SpinFock<R> given_fock() const {
        return {model.spins.front().fock_ao.clone(), model.spins.back().fock_ao.clone(), R(0),
                R(0)};
    }
    scf::SpinFock<R> formed_fock() const {
        return scf::spin_fock<R>(model.problem(), model.method, densities.alpha.view(),
                                 densities.beta.view(), true);
    }
    // The gradient with these weights, F and amplitudes.
    CorrelatedGradient<R> contract(const std::array<const Matrix<R>*, 2>& d, const Matrix<R>& o,
                                   const Matrix<R>& m, const scf::SpinFock<R>& fock,
                                   const SpinReference<R>& ref, const Mp2Densities<R>& t) const {
        PairDensity<R> pairs(ref, t, ranges(molecule.sizes), unlimited);
        const PairStream<R> given{molecule.sizes, [&](Index i) { pairs.begin(i); },
                                  [&](Index j, std::span<R> block) { pairs.fill(j, block); }};
        const CorrelationWeights<R> weights{
            *d[0],
            *d[1],
            o,
            model.n < model.k ? std::optional{linalg::ConstMatrixView<R>(m)} : std::nullopt,
            &model.reduction,
            R(0),
            pairs.empty() ? nullptr : &given};
        check(pairs.empty() == !stream, name() + ": a stream or none");
        seam::check_weights<R>(weights, molecule.sizes, model.k);
        const auto kind = basis::FunctionKind::cartesian;
        const seam::Determinant<R> determinant{
            molecule.molecule, density, densities, fock, model.reduction, kind, R(0),
            nullptr,           false};
        return seam::contract<R>(determinant, molecule.source(),
                                 seam::overlap_gap<R>(model.reduction, kind), &weights);
    }
    // The numbers of the file as the scales need them.
    Given given() const {
        Given x;
        for (std::size_t s = 0; s < 2; ++s) {
            const std::size_t from = model.spin_summed ? 0 : s;
            x.p[s] = table<R>(model.spins[from].density);
            x.f[s] = table<R>(model.spins[from].fock_ao);
            x.d[s] = table<R>(relaxed[s]);
        }
        x.omega_correlation = table<R>(omega);
        x.modes_correlation = table<R>(modes);
        if (stream)
            x.amplitudes = amplitude_sizes(reference, amplitudes);
        return x;
    }
};

// The scales of the ten terms in the file; the first five are zero in the added ones.
Terms given_of_file(const JsonValue& scales, const Table& nuclear) {
    Terms t;
    t[0] = nuclear;
    std::size_t next = 1;
    for (const char* key : {"one_electron", "two_electron", "overlap", "truncation"})
        t[next++] = scale(member(member(scales, "reference"), key));
    for (const char* key : {"one_electron", "two_electron_separable", "two_electron_nonseparable",
                            "overlap", "truncation"})
        t[next++] = scale(member(member(scales, "correlation"), key));
    return t;
}
Terms added_of_file(const JsonValue& written, Index atoms) {
    Terms t = no_terms(atoms);
    std::size_t next = 5;
    for (const char* key : {"one_electron", "two_electron_separable", "two_electron_nonseparable",
                            "overlap", "truncation"})
        t[next++] = scale(member(written, key));
    return t;
}
const JsonValue& for_type(const JsonValue& scales, long bits) {
    return member(scales, bits == 24 ? "binary32" : "wider");
}

using Limits = std::array<Table, 10>;

template <RealScalar R> class Fixture {
  public:
    Fixture(const JsonValue& gradient, const JsonValue& closed, const JsonValue& open)
        : library_(gradient, closed, open) {}

    // One of `parts` parts of the models, for the time of one test; the pairs are in part 0.
    void run(std::size_t part, std::size_t parts) {
        const auto& models = library_.models();
        check(models.size() == 37, "37 models");
        for (std::size_t i = part; i < models.size(); i += parts) {
            const Case<R> c(library_, models[i]);
            if constexpr (std::same_as<R, Binary64>)
                own_scales(c);
            pair_density(c);
            given(c);
            computed(c);
        }
        if (part == 0) {
            turned("rohf-degenerate");
            turned("scf-uhf-degenerate");
            // The fourth pair has another equation of the response, stationary only.
            for (const auto& [first, second] : {std::pair{"rhf-2-2", "uhf-closed"},
                                                std::pair{"rhf-residual", "uhf-closed-residual"},
                                                std::pair{"rhf-core", "rohf-closed"},
                                                std::pair{"rhf-dropped", "rohf-closed-dropped"}})
                two_forms(first, second);
        }
        shares_.print("contraction");
        std::cout << "  elements of the stream compared: " << elements_
                  << ", scales of this test: " << scales_ << '\n';
    }

  private:
    // e x of the file or of this test as a limit in the type.
    static Matrix<R> limit(const Table& x) {
        Matrix<R> m = rt::wide<R>(x);
        for (Index q = 0; q < m.columns(); ++q)
            for (Index p = 0; p < m.rows(); ++p)
                m(p, q) *= scalar_traits<R>::epsilon();
        return m;
    }
    void near(const std::string& kind, const Matrix<R>& got, const Matrix<R>& want,
              const Matrix<R>& limits, const std::string& name) {
        check(got.rows() == want.rows() && got.columns() == want.columns(), name + ": shape");
        for (Index q = 0; q < got.columns(); ++q)
            for (Index p = 0; p < got.rows(); ++p) {
                const std::string where =
                    name + " (" + std::to_string(p) + "," + std::to_string(q) + ")";
                check(limits(p, q) > R(0) || (got(p, q) == R(0) && want(p, q) == R(0)),
                      where + ", " + kind + ": not exactly zero");
                shares_.at_most(kind, R(got(p, q) - want(p, q)), limits(p, q), where);
            }
    }
    // All ten terms, their sums over the nuclei, and the total. The sums vanish for any weights, so
    // that their budget is that of given weights, without the errors of the weights themselves.
    void terms(const std::string& kind, const CorrelatedGradient<R>& got, const Case<R>& c,
               const std::array<Matrix<R>, 10>& limits, const std::array<Matrix<R>, 10>& given) {
        const auto found = terms_of(got);
        const Index atoms = got.total.columns();
        Matrix<R> all(3, atoms), sum(3, 1), none(3, 1);
        for (std::size_t t = 0; t < 10; ++t) {
            near(kind + term_names[t], *found[t], c.want[t], limits[t], c.name());
            rt::add(all, limits[t]);
            Matrix<R> force(3, 1), bound(3, 1);
            for (Index a = 0; a < atoms; ++a)
                for (Index d = 0; d < 3; ++d) {
                    force(d, 0) += (*found[t])(d, a);
                    bound(d, 0) += given[t](d, a);
                }
            for (Index d = 0; d < 3; ++d)
                shares_.at_most(kind + "sum of the forces", force(d, 0), bound(d, 0),
                                c.name() + ", " + term_names[t]);
        }
        near(kind + "total", got.total, c.want_total, all, c.name());
    }
    std::array<Matrix<R>, 10> limits(const Terms& x) const {
        std::array<Matrix<R>, 10> out;
        for (std::size_t t = 0; t < 10; ++t)
            out[t] = limit(x[t]);
        return out;
    }

    // Every element of `fill` for every pair of shells, in both orders of the last two functions
    // and behind (M, N) too, from active and from padded amplitudes, first shells up and down.
    void stream(const std::string& kind, const Case<R>& c, const SpinReference<R>& ref,
                const Mp2Densities<R>& t, const Matrix<R>& limits) {
        const Index k = c.model.k;
        const Matrix<R> want = triangle<R>(member(c.json, "pair_density"), k * (k + 1) / 2);
        const std::vector<ShellRange> shells = ranges(c.molecule.sizes);
        PairDensity<R> pairs(ref, t, shells, unlimited);
        const auto pair = [](Index p, Index q) -> Index {
            return p < q ? q * (q + 1) / 2 + p : p * (p + 1) / 2 + q;
        };
        for (const bool down : {false, true})
            for (Index step = 0; step < std::ssize(shells); ++step) {
                const Index m = down ? std::ssize(shells) - 1 - step : step;
                pairs.begin(m);
                const Index size = shells[at(m)].size, upto = shells[at(m)].first + size;
                for (Index n = 0; n <= m; ++n) {
                    const Index width = shells[at(n)].size;
                    std::vector<R> block(at(size * width * upto * upto));
                    pairs.fill(n, block);
                    std::size_t next = 0;
                    for (Index ka = 0; ka < upto; ++ka)
                        for (Index la = 0; la < upto; ++la)
                            for (Index nu = 0; nu < width; ++nu)
                                for (Index mu = 0; mu < size; ++mu, ++next) {
                                    const Index row =
                                        pair(shells[at(m)].first + mu, shells[at(n)].first + nu);
                                    const R limit = limits(row, pair(la, ka));
                                    check(limit > R(0) || block[next] == R(0),
                                          c.name() + ": the pair density is not exactly zero");
                                    shares_.at_most(kind, R(block[next] - want(row, pair(la, ka))),
                                                    limit, c.name());
                                    ++elements_;
                                }
                }
            }
    }
    static Matrix<R> pair_limits(const JsonValue& list, Index k) {
        const Index n = k * (k + 1) / 2;
        Table t = rt::lower(list, n, true);
        return limit(t);
    }
    void pair_density(const Case<R>& c) {
        const auto padded = amplitudes_of(c.json, c.reference, KeptAmplitudes::occupied);
        if (!c.stream) {
            for (const Mp2Densities<R>* t : {&c.amplitudes, &padded}) {
                PairDensity<R> pairs(c.reference, *t, ranges(c.molecule.sizes), unlimited);
                check(pairs.empty() && pairs.plan().peak_bytes == pairs.plan().amplitude_bytes,
                      c.name() + ": a stream without doubles");
            }
            return;
        }
        const Matrix<R> limits =
            pair_limits(member(member(c.json, "scales"), "pair_density"), c.model.k);
        stream("pair density", c, c.reference, c.amplitudes, limits);
        stream("pair density", c, c.reference, padded, limits);
    }

    void given(const Case<R>& c) {
        const auto allowed =
            limits(given_of_file(member(c.json, "scales"), c.molecule.nuclear_scale));
        const std::array<const Matrix<R>*, 2> d{&c.relaxed[0], &c.relaxed[1]};
        terms("", c.contract(d, c.omega, c.modes, c.given_fock(), c.reference, c.amplitudes), c,
              allowed, allowed);
        terms("F formed, ",
              c.contract(d, c.omega, c.modes, c.formed_fock(), c.reference, c.amplitudes), c,
              allowed, allowed);
    }

    // D, Omega_c, M_c and t of parts A, B and B2 on the same numbers.
    struct Computed {
        Mp2Densities<R> mp2;
        response::RelaxedDensities<R> x;
        std::array<Matrix<R>, 2> d;
        CorrelatedGradient<R> gradient;
        std::array<Matrix<R>, 10> limits;
    };
    Computed compute(const Case<R>& c) {
        Computed out;
        const scf::ScfProblem<R> problem = c.model.problem();
        out.mp2 =
            posthf::detail::densities<R>(c.reference, problem, KeptAmplitudes::active, unlimited);
        const auto orbitals = rt::views(c.reference);
        const auto densities = rt::views(out.mp2);
        const auto options = response::default_response_options<R>();
        out.x = response::relaxed_densities<R>(orbitals, densities, problem, c.model.reduction,
                                               nullptr, options);
        for (std::size_t s = 0; s < 2; ++s) {
            out.d[s] = out.x.relaxed_ao[c.model.spin_summed ? 0 : s].clone();
            for (Index q = 0; c.model.spin_summed && q < c.model.k; ++q)
                for (Index p = 0; p < c.model.k; ++p)
                    out.d[s](p, q) /= R(2);
        }
        const Matrix<R> none;
        out.gradient =
            c.contract({&out.d[0], &out.d[1]}, out.x.energy_weighted_correlation,
                       out.x.truncation_correlation ? *out.x.truncation_correlation : none,
                       c.formed_fock(), c.reference, out.mp2);
        // e x + e x' + w delta z.
        const JsonValue &scales = member(c.json, "scales"), &source = c.model.json;
        const long bits = scalar_traits<R>::precision();
        out.limits = limits(given_of_file(scales, c.molecule.nuclear_scale));
        const JsonValue& written = for_type(member(source, "scales"), bits);
        const JsonValue& added = for_type(scales, bits);
        check(written.is_null() == added.is_null() || !c.stream, c.name() + ": scales or none");
        if (added.is_null() || written.is_null())
            return out;
        const Index k = c.model.k;
        const rt::ScaleSet s = rt::read_scales(written, k, c.model.n, true);
        const R norm = number<R>(member(member(source, "response"), "inverse_norm").string_value());
        const R sigma = residual(orbitals, densities, problem, options, out.x, c);
        const R dz = rt::solution_error(norm, sigma, s, out.x.response.largest_multiplier);
        const Index atoms = c.want_total.columns();
        const auto extra = limits(added_of_file(added, atoms));
        const Terms w = added_of_file(member(scales, "solution"), atoms);
        for (std::size_t t = 5; t < 10; ++t)
            for (Index a = 0; a < atoms; ++a)
                for (Index d = 0; d < 3; ++d)
                    out.limits[t](d, a) += extra[t](d, a) + convert<R>(w[t](d, a)) * dz;
        return out;
    }
    // sigma, the residual of the run formed with guard digits.
    static R residual(const response::ResponseOrbitals<R>& orbitals,
                      const response::CorrelationDensities<R>& densities,
                      const scf::ScfProblem<R>& problem,
                      const response::ResponseOptions<R>& options,
                      const response::RelaxedDensities<R>& x, const Case<R>& c) {
        if (c.model.method == scf::Method::rohf) {
            const rt::CommonRun<R> run(orbitals, densities, problem, c.model.n < c.model.k, options,
                                       x, c.name());
            const rt::CommonDense<rt::Guard<R>> dense(orbitals, densities, problem);
            return run.sigma(dense, run.z());
        }
        const response::detail::Equation<R> equation(orbitals, densities, problem,
                                                     options.compensated);
        const rt::Dense<rt::Guard<R>> dense(orbitals, densities, problem);
        return rt::residual(dense, equation.right_hand_side(), rt::solution(orbitals, x));
    }
    void computed(const Case<R>& c) {
        const Computed run = compute(c);
        terms("computed, ", run.gradient, c, run.limits,
              limits(given_of_file(member(c.json, "scales"), c.molecule.nuclear_scale)));
        if (!c.stream)
            return;
        const JsonValue& scales = member(c.json, "scales");
        Matrix<R> all = pair_limits(member(scales, "pair_density"), c.model.k);
        rt::add(all, pair_limits(member(scales, "pair_density_amplitudes"), c.model.k));
        stream("computed, pair density", c, c.reference, run.mp2, all);
    }

    // One determinant in two forms: each term within the sum of both budgets.
    void two_forms(const char* first, const char* second) {
        const Case<R> a(library_, library_.model(first)), b(library_, library_.model(second));
        const auto one = [](const Case<R>& c) {
            return c.contract({&c.relaxed[0], &c.relaxed[1]}, c.omega, c.modes, c.formed_fock(),
                              c.reference, c.amplitudes);
        };
        const auto compare = [&](const std::string& kind, const CorrelatedGradient<R>& x,
                                 const CorrelatedGradient<R>& y, const std::array<Matrix<R>, 10>& p,
                                 const std::array<Matrix<R>, 10>& q) {
            const auto s = terms_of(x), t = terms_of(y);
            for (std::size_t i = 0; i < 10; ++i) {
                Matrix<R> both = p[i].clone();
                rt::add(both, q[i]);
                near(kind, *s[i], *t[i], both,
                     std::string(first) + " against " + second + ", " + term_names[i]);
            }
        };
        const auto scales = [&](const Case<R>& c) {
            return limits(given_of_file(member(c.json, "scales"), c.molecule.nuclear_scale));
        };
        compare("two forms", one(a), one(b), scales(a), scales(b));
        const Computed x = compute(a), y = compute(b);
        compare("two forms, computed", x.gradient, y.gradient, x.limits, y.limits);
    }

    // The orbitals of each pair of equal active levels turned by an angle of its own, and t along.
    void turned(const char* model) {
        const Case<R> c(library_, library_.model(model));
        SpinReference<R> ref = reference_of<R>(c.model);
        Mp2Densities<R> t = amplitudes_of(c.json, ref, KeptAmplitudes::active);
        const std::array<std::array<int, 3>, 4> angles{
            {{3, 4, 5}, {5, 12, 13}, {8, 15, 17}, {7, 24, 25}}};
        std::size_t next = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            auto& set = ref.spins[s];
            for (Index p = 0; p < set.energies.size(); ++p)
                for (Index q = p + 1; q < set.energies.size(); ++q) {
                    if (set.energies(p) != set.energies(q) ||
                        (p < set.occupied) != (q < set.occupied))
                        continue;
                    const auto [x, y, z] = angles.at(next++);
                    const R cosine = R(x) / R(z), sine = R(y) / R(z);
                    for (Index m = 0; m < c.model.k; ++m)
                        turn(set.coefficients(m, p), set.coefficients(m, q), cosine, sine);
                    turn_amplitudes(t, set, s, p, q, cosine, sine);
                }
        }
        check(next == 4, c.name() + ": four pairs of equal levels");
        const Index k = c.model.k;
        Given numbers = c.given();
        numbers.amplitudes = amplitude_sizes(ref, t);
        const Table own = pair_density_size(numbers.amplitudes, k);
        Table pairs(k * (k + 1) / 2, k * (k + 1) / 2);
        for (Index p = 0; p < k; ++p)
            for (Index q = 0; q <= p; ++q)
                for (Index r = 0; r < k; ++r)
                    for (Index s = 0; s <= r; ++s)
                        pairs(p * (p + 1) / 2 + q, r * (r + 1) / 2 + s) =
                            64 * static_cast<Binary64>(k) * own(p + k * q, r + k * s);
        stream("turned, pair density", c, ref, t, limit(pairs));
        const auto source = c.molecule.source();
        const auto allowed =
            limits(given_scales<R>(source, c.molecule.molecule, numbers, Modes(c.model.reduction)));
        terms("turned, ",
              c.contract({&c.relaxed[0], &c.relaxed[1]}, c.omega, c.modes, c.given_fock(), ref, t),
              c, allowed, allowed);
        // With the amplitudes of the file the same orbitals give another number.
        const auto wrong = c.contract({&c.relaxed[0], &c.relaxed[1]}, c.omega, c.modes,
                                      c.given_fock(), ref, c.amplitudes);
        R apart(0);
        for (Index a = 0; a < c.want_total.columns(); ++a)
            for (Index d = 0; d < 3; ++d)
                apart = math::max(apart, R(math::abs(R(wrong.two_electron_nonseparable(d, a) -
                                                       c.want[7](d, a)))));
        check(apart > R(1) / R(1000), c.name() + ": the turn changes nothing");
    }
    static void turn(R& x, R& y, const R& cosine, const R& sine) {
        const R first = cosine * x + sine * y, second = cosine * y - sine * x;
        x = first;
        y = second;
    }
    static void turn_amplitudes(Mp2Densities<R>& t, const posthf::SpinOrbitals<R>& set,
                                std::size_t s, Index p, Index q, const R& cosine, const R& sine) {
        const bool hole = p < set.occupied;
        const auto number_of = [&](Index i) -> Index {
            return hole ? std::ranges::lower_bound(set.active, i) - set.active.begin()
                        : i - set.occupied;
        };
        const Index x = number_of(p), y = number_of(q);
        for (std::size_t block = 0; block < 3; ++block)
            for (std::size_t side = 0; side < 2; ++side) {
                if ((block == 2 ? side : block) != s)
                    continue;
                auto& b = t.amplitudes[block];
                const std::size_t axis = 2 * side + (hole ? 0 : 1);
                const auto [n0, n1, n2, n3] = b.extents;
                for (Index i3 = 0; i3 < n3; ++i3)
                    for (Index i2 = 0; i2 < n2; ++i2)
                        for (Index i1 = 0; i1 < n1; ++i1)
                            for (Index i0 = 0; i0 < n0; ++i0) {
                                std::array<Index, 4> i{i0, i1, i2, i3};
                                if (i[axis] != x)
                                    continue;
                                const auto place = [&](const std::array<Index, 4>& j) -> Index {
                                    return j[0] + n0 * (j[1] + n1 * (j[2] + n2 * j[3]));
                                };
                                R& first = b.values(place(i));
                                i[axis] = y;
                                turn(first, b.values(place(i)), cosine, sine);
                            }
            }
    }

    // The scales that this test forms, against those of the file.
    void own_scales(const Case<R>& c) {
        rt::SixDigits six(c.name());
        const JsonValue &scales = member(c.json, "scales"),
                        &source = member(c.model.json, "scales");
        const Index k = c.model.k, atoms = c.want_total.columns();
        const Given numbers = c.given();
        const Modes modes(c.model.reduction);
        const auto blocks = c.molecule.source();
        const auto compare = [&](const Terms& own, const Terms& file) {
            for (std::size_t t = 0; t < 10; ++t)
                six.list(own[t].values, file[t].values);
        };
        compare(given_scales<R>(blocks, c.molecule.molecule, numbers, modes),
                given_of_file(scales, c.molecule.nuclear_scale));
        const auto pairs = [&](const AmplitudeSizes& t, const char* key, Real64 factor) {
            const Table own = pair_density_size(t, k),
                        file = rt::lower(member(scales, key), k * (k + 1) / 2, true);
            std::vector<Binary64> x, y;
            for (Index p = 0; p < k; ++p)
                for (Index q = 0; q <= p; ++q)
                    for (Index r = 0; r < k; ++r)
                        for (Index s = 0; s <= r; ++s) {
                            x.push_back(factor * own(p + k * q, r + k * s));
                            y.push_back(file(p * (p + 1) / 2 + q, r * (r + 1) / 2 + s));
                        }
            six.list(x, y);
        };
        AmplitudeSizes errors;
        if (c.stream) {
            errors = amplitude_errors<R>(c.reference, c.model.problem().eri);
            pairs(numbers.amplitudes, "pair_density", 64 * static_cast<Binary64>(k));
            pairs(errors, "pair_density_amplitudes", 1);
        }
        for (const char* key : {"binary32", "wider", "solution"}) {
            const JsonValue &x = member(source, key), &y = member(scales, key);
            if (x.is_null() || y.is_null())
                continue;
            const rt::ScaleSet s =
                rt::read_scales(x, k, c.model.n, std::string_view(key) != "solution");
            std::array<Table, 2> d;
            for (std::size_t spin = 0; spin < 2; ++spin)
                d[spin] =
                    c.model.spin_summed ? scaled(s.relaxed[0], Real64(1) / 2) : s.relaxed[spin];
            const AmplitudeSizes none;
            compare(computed_scales<R>(blocks, atoms, numbers, d, s.energy_weighted_correlation,
                                       s.truncation_correlation,
                                       std::string_view(key) == "solution" ? none : errors, modes),
                    added_of_file(y, atoms));
        }
        scales_ += six.count();
    }

    Library<R> library_;
    Shares<R> shares_;
    long elements_ = 0;
    int scales_ = 0;
};

} // namespace

// Usage: test_correlated_gradient GRADIENT RESPONSE ROHF-RESPONSE TYPE [PART PARTS]
//        TYPE: binary (all of them), binary32, binary64, binary128, 256, 512
int main(int argc, char** argv) {
    try {
        check(argc == 5 || argc == 7, "wrong arguments");
        const std::string_view type = argv[4];
        const std::size_t part = argc == 7 ? std::stoul(argv[5]) : 0,
                          parts = argc == 7 ? std::stoul(argv[6]) : 1;
        check(part < parts, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue gradient = io::read_json_file(argv[1]),
                        closed = io::read_json_file(argv[2]), open = io::read_json_file(argv[3]);
        check(member(gradient, "format").string_value() == "mahoqc-correlated-gradient-reference",
              "not the fixture of this test");
        const auto run = [&]<RealScalar R>(std::type_identity<R>) {
            Fixture<R>(gradient, closed, open).run(part, parts);
        };
        if (type.starts_with("binary")) { // one of them, or all
            const auto wanted = [&](std::string_view name) {
                return type == "binary" || type == name;
            };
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
        run(std::type_identity<MultiPrecision>{});
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

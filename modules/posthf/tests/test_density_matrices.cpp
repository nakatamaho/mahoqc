// The density matrices of orders one and two of the second-order energy, MPG-EQ-011 to MPG-EQ-019,
// against the numbers of tools/reference/mp2_gradient_matrices.py, a determinant made by hand, the
// packed files of the verifier, a singular response, and planted defects for every check. Budgets,
// cases and limits: docs/verification/mp2-gradients.md, "Budgets of part D" and "Tests of the
// program". No model is left out in any type.
#include "density_matrix_checks.hpp"
#include "density_matrix_singular.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/posthf/open_shell.hpp"
#include "mahoqc/rdm/derived.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using namespace mahoqc::posthf::test;

// Limits for both orders in the places of the matrices.
template <RealScalar R> struct Limits {
    std::array<std::vector<R>, 2> one;
    std::array<std::vector<R>, 3> two;
};

template <RealScalar R> class Fixture {
  public:
    explicit Fixture(const Files& files) : files_(files) {}

    void run(std::size_t part, std::size_t parts) {
        const auto& models = member(files_.matrices, "models").elements();
        check(models.size() == 48, "48 models");
        for (std::size_t i = part; i < models.size(); i += parts) {
            const MatrixCase<R> c(models[i], files_.source(models[i]));
            given(c);
            computed(c);
        }
        if (part == 0) {
            anchors();
            for (const char* model : {"rohf-degenerate", "scf-rohf-degenerate"})
                turned(model);
            for (const auto& [first, second] : {std::pair{"rhf-2-2", "uhf-closed"},
                                                std::pair{"rhf-residual", "uhf-closed-residual"},
                                                std::pair{"rhf-core", "rohf-closed"},
                                                std::pair{"rhf-dropped", "rohf-closed-dropped"}})
                two_forms(first, second);
        }
        shares_.print("density matrices");
        std::cout << "  elements compared: " << elements_ << ", exact zeros and integers " << exact_
                  << ", residual determinants with two targets " << targets_
                  << ", ROHF models without D from given numbers " << without_ << '\n';
    }

  private:
    static R epsilon() { return scalar_traits<R>::epsilon(); }
    const JsonValue& model(std::string_view name) const { return rt::named(files_.matrices, name); }

    // ---- comparisons ----
    void near(const std::string& kind, linalg::ConstVectorView<R> got, const std::vector<R>& want,
              const std::vector<R>& limit, const std::string& what) {
        check(got.size() == std::ssize(want) && want.size() == limit.size(),
              what + ", " + kind + ": number of elements");
        for (Index i = 0; i < got.size(); ++i) {
            const R &x = got(i), &y = want[place(i)], &l = limit[place(i)];
            const std::string where = what + " element " + std::to_string(i);
            if (l == R(0)) {
                check(x == y, where + ", " + kind + ": not exactly equal");
                ++exact_;
            }
            shares_.at_most(kind, R(x - y), l, where);
            ++elements_;
        }
    }
    void compare(const std::string& kind, const Pair<R>& got, const FileMatrices<R>& want,
                 const Limits<R>& limit, const std::string& what) {
        near(kind + "one", got.one.block(0), want.one[1], limit.one[1], what + " beta");
        near(kind + "one", got.one.block(1), want.one[0], limit.one[0], what + " alpha");
        for (const Index k : {0, 1, 2})
            near(kind + "two", got.two.block(k), want.two[place(k)], limit.two[place(k)],
                 what + " block " + std::to_string(k));
    }

    // ---- scales ----
    static Limits<R> given_limits(const GivenScales& s, Index n) {
        Limits<R> out;
        const auto limit = [](Real64 x) -> R { return epsilon() * convert<R>(x); };
        for (std::size_t spin = 0; spin < 2; ++spin)
            for (Index p = 0; p < n; ++p)
                for (Index q = 0; q <= p; ++q)
                    out.one[spin].push_back(limit(s.one(spin, p, q)));
        every_element(n, [&](Index k, Index, Index p, Index q, Index r, Index u) {
            const auto [a, b] = spins_of[place(k)];
            out.two[place(k)].push_back(limit(s.two(a, b, p, q, r, u).scale()));
        });
        return out;
    }
    // e x + w delta z of the file; zero without a gap.
    struct FileLimits {
        Limits<R> matrices;
        std::array<std::vector<R>, 2> functions;
    };
    static FileLimits file_limits(const MatrixCase<R>& c, Mp2Matrices kind, const R& dz,
                                  const FileMatrices<R>& want) {
        const JsonValue& scales = member(c.json, "scales");
        const JsonValue& own =
            member(scales, scalar_traits<R>::precision() == 24 ? "binary32" : "wider");
        FileLimits out;
        if (own.is_null()) {
            for (std::size_t s = 0; s < 2; ++s)
                out.matrices.one[s].assign(want.one[s].size(), R(0));
            for (std::size_t k = 0; k < 3; ++k)
                out.matrices.two[k].assign(want.two[k].size(), R(0));
            return out;
        }
        const std::vector<Binary64> values = rt::numbers<Binary64>(member(scales, "values"));
        const FileMatrices<Binary64> x(own.elements().at(kind == relaxed ? 1 : 0), values, true);
        std::optional<FileMatrices<Binary64>> w;
        if (kind == relaxed)
            w.emplace(member(scales, "solution").elements().at(0), values, true);
        const auto both = [&](const std::vector<Binary64>& a, const std::vector<Binary64>* b) {
            std::vector<R> all;
            for (std::size_t i = 0; i < a.size(); ++i)
                all.push_back(epsilon() * convert<R>(a[i]) +
                              (b == nullptr ? R(0) : R(convert<R>(b->at(i)) * dz)));
            return all;
        };
        for (std::size_t s = 0; s < 2; ++s) {
            out.matrices.one[s] = both(x.one[s], w ? &w->one[s] : nullptr);
            out.functions[s] = both(x.functions[s], w ? &w->functions[s] : nullptr);
        }
        for (std::size_t k = 0; k < 3; ++k)
            out.matrices.two[k] = both(x.two[k], w ? &w->two[k] : nullptr);
        return out;
    }

    // ---- what is compared for both kinds of input ----
    // C gamma C^T from the matrix of order one, for models with equal levels.
    void over_functions(const std::string& kind, const MatrixCase<R>& c,
                        const DensityMatrix<R>& one, const FileMatrices<R>& want,
                        const std::array<std::vector<R>, 2>& limit) {
        if (want.functions[0].empty())
            return;
        for (std::size_t s = 0; s < 2; ++s) {
            const Index n = c.model.n, k = c.model.k;
            const auto block = one.block(s == 0 ? 1 : 0);
            Matrix<R> gamma(n, n);
            for (Index p = 0; p < n; ++p)
                for (Index q = 0; q <= p; ++q)
                    gamma(p, q) = gamma(q, p) = block(lower_place(p, q));
            const Matrix<R>& orbitals = c.common()
                                            ? c.reference.common.coefficients
                                            : c.reference.spins[c.closed() ? 0 : s].coefficients;
            const Matrix<R> over = product(product(orbitals, gamma), transposed(orbitals));
            Vector<R> list(k * (k + 1) / 2);
            for (Index p = 0; p < k; ++p)
                for (Index q = 0; q <= p; ++q)
                    list(lower_place(p, q)) = over(p, q);
            near(kind + "over functions", list, want.functions[s], limit[s], c.name());
        }
    }
    // The four partial traces and the whole one against the file, with the sums of the limits of
    // their elements and 64 K e for the additions.
    void traces(const std::string& kind, const MatrixCase<R>& c, Mp2Matrices which,
                const DensityMatrix<R>& two, const Limits<R>& limit, const R& whole_trace) {
        const Index n = c.model.n;
        DensityMatrix<R> limits(2, n, two.electrons());
        for (const Index k : {0, 1, 2})
            for (Index i = 0; i < limits.block(k).size(); ++i)
                limits.block(k)(i) = limit.two[place(k)][place(i)];
        const JsonValue& file = member(c.pair(which), "partial_traces");
        const R unit = R(64) * whole<R>(c.model.k) * epsilon();
        R all(0), all_size(0);
        for (const auto& [name, sigma, tau] :
             {std::tuple{"alpha_alpha", 0, 0}, std::tuple{"alpha_beta", 0, 1},
              std::tuple{"beta_alpha", 1, 0}, std::tuple{"beta_beta", 1, 1}}) {
            const JsonValue* list = file.find(name);
            if (list == nullptr) { // RHF
                check(c.closed() && sigma == 1, c.name() + ": no partial trace " + name);
                list = file.find(tau == 1 ? "alpha_alpha" : "alpha_beta");
            }
            const std::vector<R> want = listed(*list, c.file_values);
            const auto traced = rdm::partial_trace(two, tau == 0 ? rdm::RemovedSpin::alpha
                                                                 : rdm::RemovedSpin::beta);
            std::vector<R> bound;
            for (Index p = 0; p < n; ++p)
                for (Index q = 0; q <= p; ++q) {
                    R sum(0);
                    for (Index r = 0; r < n; ++r) {
                        const std::array<Index, 2> up{sigma * n + p, tau * n + r},
                            down{sigma * n + q, tau * n + r};
                        const R size = math::abs(two.element(up, down));
                        sum += math::abs(limits.element(up, down)) + unit * size;
                        if (p == q)
                            all_size += math::abs(limits.element(up, down)) + unit * size;
                    }
                    bound.push_back(sum);
                }
            Vector<R> found(std::ssize(want));
            for (Index i = 0; i < found.size(); ++i)
                found(i) = traced.values((sigma == 0 ? n * (n + 1) / 2 : 0) + i);
            near(kind + "partial traces", found, want, bound, c.name() + " " + name);
        }
        all = number<R>(member(c.pair(which), "whole_trace").string_value());
        shares_.at_most(kind + "whole trace", R(whole_trace - all), all_size, c.name());
    }

    void record(const std::vector<Mp2DensityCheck<R>>& checks, const std::string& what) {
        require_checks<R>(checks);
        for (const auto& x : checks)
            shares_.at_most("check " + std::string(x.check), x.value, x.limit, what);
    }

    // The function of the single elements and both readers at every place, those included that no
    // stored element has: antisymmetry in each pair and the exchange of both pairs.
    void full_tensor(const MatrixCase<R>& c, const Mp2FrameDensities<R>& d,
                     const Mp2FrameAmplitudes<R>& t, const DensityMatrix<R>& two,
                     const GivenScales& scale) {
        const posthf::detail::TwoParticleElements<R> element(c.reference, d, t);
        const posthf::detail::PackedReader<R> reader(two);
        const Index n = c.model.n;
        for (const auto& [a, b] :
             {std::pair<std::size_t, std::size_t>{0, 0}, {0, 1}, {1, 0}, {1, 1}})
            for (Index s = 0; s < n; ++s)
                for (Index r = 0; r < n; ++r)
                    for (Index q = 0; q < n; ++q)
                        for (Index p = 0; p < n; ++p) {
                            const auto at = [n](std::size_t spin, Index x) -> Index {
                                return static_cast<Index>(spin) * n + x;
                            };
                            const std::array<Index, 2> up{at(a, p), at(b, q)},
                                down{at(a, r), at(b, s)};
                            const R want = two.element(up, down);
                            // Turned amplitudes have the error of their turns at each place.
                            const R budget =
                                epsilon() * convert<R>(scale.two(a, b, p, q, r, s).scale() +
                                                       stored(scale, a, b, p, q, r, s));
                            shares_.at_most("every place", R(element(a, b, p, q, r, s) - want),
                                            budget, c.name());
                            if (a <= b)
                                check(reader(a == b ? (a == 0 ? 2 : 0) : 1, p, q, r, s) == want,
                                      c.name() + ": the reader of a block");
                        }
    }

    // The scale of the stored element that stands for a place.
    static Real64 stored(const GivenScales& scale, std::size_t a, std::size_t b, Index p, Index q,
                         Index r, Index s) {
        if (a > b)
            return stored(scale, b, a, q, p, s, r);
        if (a == b && p > q)
            std::swap(p, q);
        if (a == b && r > s)
            std::swap(r, s);
        if (std::pair{s, r} < std::pair{q, p}) {
            std::swap(p, r);
            std::swap(q, s);
        }
        return scale.two(a, b, p, q, r, s).scale();
    }

    // ---- given matrices ----
    void given(const MatrixCase<R>& c) {
        const auto matrices = c.matrices();
        const JsonValue& list = files_.amplitudes(c.json);
        const auto d0 = c.correction();
        const auto d = c.relaxed();
        without_ += d ? 0 : 1;
        for (const KeptAmplitudes kept : {KeptAmplitudes::active, KeptAmplitudes::occupied}) {
            if (c.common() && kept == KeptAmplitudes::active)
                continue;
            auto t = scf_gradient::test::amplitudes_of(list, c.reference, kept);
            const GivenScales before(c.reference, std::span(d0), t.amplitudes, kept);
            const auto frame_t = matrices.rotate_amplitudes(t);
            check(t.amplitudes.empty() && t.kept == KeptAmplitudes::none,
                  c.name() + ": the amplitudes are still there");
            const auto frame0 = matrices.rotate_density(d0);
            const Pair<R> first{matrices.density_one(d0), matrices.density_two(frame0, frame_t)};
            const Limits<R> limit = given_limits(before, c.model.n);
            const auto want = c.wanted(unrelaxed);
            compare("given, unrelaxed, ", first, want, limit, c.name());
            traces("given, ", c, unrelaxed, first.two, limit, traced(first.two));
            functions(c, before, first.one, want);
            full_tensor(c, frame0, frame_t, first.two, before);
            if (!d)
                continue;
            t = scf_gradient::test::amplitudes_of(list, c.reference, kept);
            const GivenScales after(c.reference, std::span(*d), t.amplitudes, kept);
            const Mp2FrameDensities<R> frame = matrices.rotate_density(*d);
            const Pair<R> direct{matrices.density_one(*d), matrices.density_two(frame, frame_t)};
            const Limits<R> relaxed_limit = given_limits(after, c.model.n);
            const auto wanted = c.wanted(relaxed);
            compare("given, relaxed, ", direct, wanted, relaxed_limit, c.name());
            traces("given, ", c, relaxed, direct.two, relaxed_limit, traced(direct.two));
            functions(c, after, direct.one, wanted);
            full_tensor(c, frame, frame_t, direct.two, after);
            DensityMatrix<R> updated = copy(first.two);
            matrices.relax(updated, frame0, frame);
            compare_update(shares_, first.two, updated, direct.two, before, after, c.name());
        }
    }
    static R traced(const DensityMatrix<R>& two) {
        return R(2) *
               (rdm::block_trace(two, 0) + rdm::block_trace(two, 1) + rdm::block_trace(two, 2));
    }
    void functions(const MatrixCase<R>& c, const GivenScales& s, const DensityMatrix<R>& one,
                   const FileMatrices<R>& want) {
        std::array<std::vector<R>, 2> limit;
        for (std::size_t spin = 0; spin < 2 && !want.functions[0].empty(); ++spin) {
            const Table over = s.functions(spin);
            for (Index p = 0; p < c.model.k; ++p)
                for (Index q = 0; q <= p; ++q)
                    limit[spin].push_back(epsilon() * convert<R>(over(p, q)));
        }
        over_functions("given, ", c, one, want, limit);
    }

    // ---- computed matrices ----
    struct Computed {
        Mp2Densities<R> mp2;
        response::RelaxedDensities<R> x;
        std::vector<Pair<R>> pairs; // unrelaxed, relaxed
        std::vector<FileLimits> limits;
        R dz{};
    };
    Computed compute(const MatrixCase<R>& c, const SpinReference<R>& reference) {
        Computed out;
        const auto matrices = Mp2DensityMatrices<R>(reference, c.problem, c.model.reduction);
        const KeptAmplitudes kept = order_two_amplitudes(c.model.method);
        out.mp2 = posthf::detail::densities<R>(reference, c.problem, kept, unlimited);
        const auto orbitals = rt::views(reference);
        const auto densities = rt::views(out.mp2);
        const auto options = response::default_response_options<R>();
        out.x = response::relaxed_densities<R>(orbitals, densities, c.problem, c.model.reduction,
                                               nullptr, options);
        const JsonValue& written =
            member(member(c.model.json, "scales"),
                   scalar_traits<R>::precision() == 24 ? "binary32" : "wider");
        if (!written.is_null()) {
            const rt::ScaleSet s = rt::read_scales(written, c.model.k, c.model.n, true);
            const R norm =
                number<R>(member(member(c.model.json, "response"), "inverse_norm").string_value());
            const R sigma = rt::run_residual(orbitals, densities, c.problem, c.model.n < c.model.k,
                                             options, out.x, c.name());
            out.dz = rt::solution_error(norm, sigma, s, out.x.response.largest_multiplier);
        }
        const auto frame0 = matrices.rotate_density(out.mp2.correction),
                   frame = matrices.rotate_density(out.x.relaxed);
        auto taken = posthf::detail::densities<R>(reference, c.problem, kept, unlimited);
        const auto t = matrices.rotate_amplitudes(taken);
        out.pairs.push_back(
            {matrices.density_one(out.mp2.correction), matrices.density_two(frame0, t)});
        DensityMatrix<R> two = copy(out.pairs[0].two);
        matrices.relax(two, frame0, frame);
        out.pairs.push_back({matrices.density_one(out.x.relaxed), std::move(two)});
        for (const Mp2Matrices kind : {unrelaxed, relaxed})
            out.limits.push_back(file_limits(c, kind, out.dz, c.wanted(kind)));
        return out;
    }
    void computed(const MatrixCase<R>& c) {
        const Computed run = compute(c, c.reference);
        const auto matrices = c.matrices();
        Mp2CheckEnergies<R> energies = c.energies;
        const R exact_correction = energies.correction;
        energies.correction = run.x.energy_correction;
        record(matrices.check_one(run.mp2, energies), c.name());
        record(matrices.check_one(run.mp2, run.x.relaxed, energies), c.name());
        // 2 sum |g_j| over the unknowns.
        R conditions(0);
        if (c.common()) {
            for (const R& g :
                 rt::numbers<R>(member(member(c.model.json, "response"), "conditions")))
                conditions += math::abs(g);
        } else {
            for (const auto& s : c.model.spins)
                for (Index i = 0; i < s.occupied; ++i)
                    for (Index a = s.occupied; a < c.model.n; ++a)
                        conditions += math::abs(s.fock(a, i));
        }
        for (const Mp2Matrices kind : {unrelaxed, relaxed}) {
            const std::size_t at = kind == relaxed ? 1 : 0;
            const std::string label = std::string("computed, ") + name_of(kind) + ", ";
            const auto want = c.wanted(kind);
            const auto& limit = run.limits[at];
            const auto& d = kind == relaxed ? run.x.relaxed : run.mp2.correction;
            compare(label, run.pairs[at], want, limit.matrices, c.name());
            over_functions("computed, ", c, run.pairs[at].one, want, limit.functions);
            const auto found = matrices.occupations(d);
            record(matrices.check_occupations(kind, d, found), c.name());
            occupations(c, kind, found, run.pairs[at].one, limit.matrices);
            const auto values =
                matrices.check_two(kind, run.pairs[at].two, matrices.rotate_density(d),
                                   matrices.limits(run.mp2, d), energies);
            record(values.checks, c.name());
            traces("computed, ", c, kind, run.pairs[at].two, limit.matrices, values.whole_trace);
            // Against the exact energy of the file, and for a determinant with a residual far from
            // the other target.
            const R exact = number<R>(member(c.pair(kind), "energy").string_value());
            const R budget = values.checks.back().limit +
                             (kind == relaxed ? R(R(2) * run.dz * conditions) : R(0));
            shares_.at_most("energy", R(values.energy - exact), budget, c.name());
            check(values.target ==
                      R(energies.total + (kind == relaxed ? energies.correction : R(0))),
                  c.name() + ": the target of the energy");
            if (scalar_traits<R>::precision() >= 113 && exact_correction != R(0)) {
                const R other =
                    kind == relaxed ? c.energies.total : R(c.energies.total + exact_correction);
                check(math::abs(R(values.energy - other)) > R(1000) * budget,
                      c.name() + ": the two targets are not told apart");
                targets_ += kind == relaxed ? 1 : 0;
            }
        }
    }
    void occupations(const MatrixCase<R>& c, Mp2Matrices kind, const Mp2Occupations<R>& found,
                     const DensityMatrix<R>& one, const Limits<R>& limit) {
        const Index n = c.model.n;
        const JsonValue& file = member(c.pair(kind), "occupations");
        const R unit = R(64) * whole<R>(c.model.k) * epsilon();
        std::array<R, 2> error{}, norm{};
        for (std::size_t s = 0; s < 2; ++s)
            for (Index p = 0; p < n; ++p) {
                R row(0), size(0);
                for (Index q = 0; q < n; ++q) {
                    const Index at = lower_place(std::max(p, q), std::min(p, q));
                    row += limit.one[s][place(at)];
                    size += math::abs(one.block(s == 0 ? 1 : 0)(at));
                }
                error[s] = math::max(error[s], row);
                norm[s] = math::max(norm[s], size);
            }
        const auto compare = [&](const Vector<R>& got, const char* key, const R& budget) {
            const std::vector<R> want = rt::numbers<R>(member(file, key));
            check(got.size() == n && std::ssize(want) == n,
                  c.name() + ": " + std::to_string(got.size()) + " occupations " + key);
            for (Index i = 0; i < n; ++i) {
                shares_.at_most("occupations", R(got(i) - want[place(i)]), budget,
                                c.name() + " " + key + " " + std::to_string(i));
                check(i == 0 || got(i) <= got(i - 1), c.name() + ": order of the occupations");
            }
        };
        const std::optional<R> tau = linalg::metric_limit<R>(c.model.reduction.spectrum, n);
        check(tau.has_value(), c.name() + ": no limit of the metric");
        compare(found.spin_summed, "spin_summed",
                R(error[0] + error[1] + (unit + R(2) * *tau) * (norm[0] + norm[1])));
        check(found.spins.size() == (c.closed() ? 0U : 2U),
              c.name() + ": spins of the occupations");
        if (!c.closed()) {
            compare(found.spins[0], "alpha", R(error[0] + unit * norm[0]));
            compare(found.spins[1], "beta", R(error[1] + unit * norm[1]));
        }
    }

    // ---- other orbitals and forms ----
    // Semicanonical orbitals turned inside each level: the matrices over the common orbitals stay.
    void turned(const char* name) {
        const JsonValue& json = model(name);
        const MatrixCase<R> c(json, files_.source(json));
        SpinReference<R> ref = scf_gradient::test::reference_of<R>(c.model);
        int turns = 0;
        for (auto& s : ref.spins) {
            for (Index p = 0; p < c.model.n; ++p)
                for (Index q = p + 1; q < c.model.n; ++q) {
                    const bool same_space = (p < s.occupied) == (q < s.occupied),
                               frozen = std::ranges::binary_search(s.frozen, p) !=
                                        std::ranges::binary_search(s.frozen, q);
                    if (!same_space || frozen || s.energies(p) != s.energies(q))
                        continue;
                    ++turns;
                    for (Matrix<R>* m : {&s.coefficients, &s.rotation})
                        for (Index i = 0; i < m->rows(); ++i) {
                            const R x = (*m)(i, p), y = (*m)(i, q);
                            (*m)(i, p) = (R(3) * x + R(4) * y) / R(5);
                            (*m)(i, q) = (R(3) * y - R(4) * x) / R(5);
                        }
                }
            s.fock = over_orbitals<R>(s.fock_ao, s.coefficients);
        }
        check(turns > 0, c.name() + ": no equal levels");
        const Computed run = compute(c, ref);
        for (const Mp2Matrices kind : {unrelaxed, relaxed}) {
            const std::size_t at = kind == relaxed ? 1 : 0;
            compare("turned, ", run.pairs[at], c.wanted(kind), run.limits[at].matrices, c.name());
        }
    }
    // One closed shell in two forms. The orbitals of the outputs are the same or, for ROHF, turned
    // inside the spaces: every index of the first matrices is carried to the second orbitals.
    void two_forms(const char* first, const char* second) {
        const MatrixCase<R> a(model(first), files_.source(model(first))),
            b(model(second), files_.source(model(second)));
        const auto orbitals = [](const MatrixCase<R>& c) -> const Matrix<R>& {
            return c.common() ? c.reference.common.coefficients
                              : c.reference.spins.back().coefficients;
        };
        const bool turned = b.common();
        check(turned || (same_matrix(orbitals(a), orbitals(b)) &&
                         same_matrix(orbitals(b), b.reference.spins[0].coefficients)),
              std::string(first) + " and " + second + ": other orbitals");
        const Index n = a.model.n;
        const Matrix<R>&left = orbitals(a), &right = orbitals(b);
        const Matrix<R> v = product(transposed(left), product(a.model.overlap, right)),
                        size = product(magnitudes(transposed(left)),
                                       product(magnitudes(a.model.overlap), magnitudes(right)));
        const R unit = R(64) * whole<R>(a.model.k) * epsilon();
        // Values and limits over all places, one index after the other.
        const auto carry = [&](std::vector<R>& x, std::vector<R>& limit, Index indices) {
            for (Index axis = 0, stride = 1; turned && axis < indices; ++axis, stride *= n) {
                std::vector<R> y(x.size()), l(x.size());
                for (Index at = 0; at < std::ssize(x); ++at)
                    for (Index q = 0; q < n; ++q) {
                        const Index from = at / stride % n;
                        const std::size_t to = place(at + (q - from) * stride);
                        y[to] += v(from, q) * x[place(at)];
                        l[to] += math::abs(v(from, q)) * limit[place(at)] +
                                 R(2) * unit * size(from, q) * math::abs(x[place(at)]);
                    }
                x = std::move(y);
                limit = std::move(l);
            }
        };
        const Computed x = compute(a, a.reference), y = compute(b, b.reference);
        const std::string what = std::string(first) + " against " + second;
        for (const std::size_t kind : {0U, 1U}) {
            const auto &p = x.limits[kind].matrices, &q = y.limits[kind].matrices;
            for (const std::size_t s : {0U, 1U}) {
                const Index k = s == 0 ? 1 : 0;
                const auto from = x.pairs[kind].one.block(k), to = y.pairs[kind].one.block(k);
                std::vector<R> value, limit;
                for (Index c = 0; c < n; ++c)
                    for (Index r = 0; r < n; ++r) {
                        const Index at = lower_place(std::max(r, c), std::min(r, c));
                        value.push_back(from(at));
                        limit.push_back(p.one[s][place(at)]);
                    }
                carry(value, limit, 2);
                for (Index c = 0; c < n; ++c)
                    for (Index r = 0; r <= c; ++r)
                        shares_.at_most(
                            "two forms", R(value[place(r + n * c)] - to(lower_place(c, r))),
                            R(limit[place(r + n * c)] + q.one[s][place(lower_place(c, r))]), what);
            }
            const DensityMatrix<R>& two = x.pairs[kind].two;
            DensityMatrix<R> limits(2, n, two.electrons());
            for (const Index k : {0, 1, 2})
                for (Index i = 0; i < limits.block(k).size(); ++i)
                    limits.block(k)(i) = p.two[place(k)][place(i)];
            const posthf::detail::PackedReader<R> reader(two), bounds(limits);
            for (const Index k : {0, 1, 2}) {
                std::vector<R> value, limit;
                for (Index s = 0; s < n; ++s)
                    for (Index r = 0; r < n; ++r)
                        for (Index c = 0; c < n; ++c)
                            for (Index d = 0; d < n; ++d) {
                                value.push_back(reader(k, d, c, r, s));
                                limit.push_back(math::abs(bounds(k, d, c, r, s)));
                            }
                carry(value, limit, 4);
                every_element(n, [&](Index block, Index i, Index d, Index c, Index r, Index s) {
                    if (block != k)
                        return;
                    const std::size_t at = place(d + n * (c + n * (r + n * s)));
                    shares_.at_most("two forms", R(value[at] - y.pairs[kind].two.block(k)(i)),
                                    R(limit[at] + q.two[place(k)][place(i)]), what);
                });
            }
        }
    }

    // The five scales that were calculated from the files with fractions, before this code.
    void anchors() {
        if constexpr (!std::same_as<R, Binary64>)
            return;
        const auto near = [&](const char* name, bool order_two, Mp2Matrices kind,
                              std::array<std::size_t, 2> spins, std::array<Index, 4> i,
                              const char* want) {
            const MatrixCase<R> c(model(name), files_.source(model(name)));
            const KeptAmplitudes kept = KeptAmplitudes::occupied;
            const auto t =
                scf_gradient::test::amplitudes_of(files_.amplitudes(c.json), c.reference, kept);
            const auto d = kind == relaxed ? c.relaxed() : c.correction();
            if (!d)
                return;
            const GivenScales s(c.reference, std::span(*d), t.amplitudes, kept);
            const Real64 own = order_two ? s.two(spins[0], spins[1], i[0], i[1], i[2], i[3]).scale()
                                         : s.one(spins[0], i[0], i[1]);
            const Real64 value = number<Binary64>(want);
            check(math::abs(own - value) < value / 100000,
                  std::string(name) + ": a scale for given matrices, " + format_decimal(own));
        };
        near("rhf-2-2", true, relaxed, {0, 0}, {0, 1, 2, 3}, "3/10");
        near("rhf-dropped", false, unrelaxed, {0, 0}, {1, 1, 0, 0}, "19682713/18000000");
        near("uhf-dropped", true, relaxed, {1, 1}, {0, 2, 0, 2}, "1015730753/1300500000000");
        near("rohf-residual", true, unrelaxed, {0, 1}, {0, 0, 3, 2},
             "323724725500437/8544921875000");
        near("rohf-residual", false, unrelaxed, {1, 1}, {1, 0, 0, 0},
             "156501009550730287/6835937500000000");
    }

    const Files& files_;
    Shares<R> shares_;
    long elements_ = 0, exact_ = 0;
    int targets_ = 0, without_ = 0;
};

// ---- turns by hand --------------------------------------------------------------------------

// Five functions that are the common orbitals, three occupied for each spin of which the first is
// frozen, D = 0 and t_12^34 = x of one spin as the only amplitude. No model of the fixture sees
// whether the two occupied turns of beta beta are missing.
template <RealScalar R> struct Hand {
    SpinReference<R> reference;
    Matrix<R> unit_matrix{5, 5}, zero{5, 5};
    std::vector<R> eri = std::vector<R>(625);
    scf::Orthogonalization<R> reduction;
    scf::ScfProblem<R> problem;

    Hand() : problem{unit_matrix, zero, zero, eri, {5, 5, 5, 5}, 3, 3, R(0)} {
        const std::array<std::array<int, 3>, 3> occupied{{{2, -2, 1}, {1, 2, 2}, {2, 1, -2}}};
        const std::array<std::array<int, 2>, 2> virtuals{{{3, 4}, {4, -3}}};
        reduction.spectrum = Vector<R>(5);
        reduction.x = Matrix<R>(5, 5);
        for (Index i = 0; i < 5; ++i) {
            unit_matrix(i, i) = reduction.x(i, i) = R(1);
            reduction.spectrum(i) = R(1);
        }
        reference.method = scf::Method::rohf;
        reference.common.coefficients = unit_matrix.clone();
        reference.common.closed = 3;
        reference.common.virtuals = 2;
        for (int spin = 0; spin < 2; ++spin) {
            SpinOrbitals<R> s;
            s.rotation = Matrix<R>(5, 5);
            for (Index q = 0; q < 3; ++q)
                for (Index p = 0; p < 3; ++p)
                    s.rotation(p, q) = R(occupied[place(p)][place(q)]) / R(3);
            for (Index q = 0; q < 2; ++q)
                for (Index p = 0; p < 2; ++p)
                    s.rotation(3 + p, 3 + q) = R(virtuals[place(p)][place(q)]) / R(5);
            s.coefficients = s.rotation.clone();
            s.fock = Matrix<R>(5, 5);
            s.energies = Vector<R>(5);
            for (Index p = 0; p < 5; ++p)
                s.energies(p) = s.fock(p, p) = R(p < 3 ? static_cast<int>(p) - 4 : 1);
            s.occupied = 3;
            s.frozen = {0};
            s.active = {1, 2};
            reference.spins.push_back(std::move(s));
        }
    }
    Hand(const Hand&) = delete;
    Hand& operator=(const Hand&) = delete;
};

// The energy of order two for orbitals that are the functions, where every transformed integral is
// one of the given numbers: the bits of sums over p, r, q, s and over the elements of a column, the
// columns, the spins, each closed before the next begins. Returns whether one long sum has other
// bits.
template <RealScalar R> bool summation(Index seed) {
    Hand<R> h;
    // With an odd seed no integrals, so that the last digits of the one-electron part are seen.
    for (std::size_t i = 0; i < h.eri.size() && seed % 2 == 0; ++i)
        h.eri[i] = whole<R>((static_cast<Index>(i * i) + 31 * seed) % 1009 - 504) / R(7);
    for (Index q = 0; q < 5; ++q)
        for (Index p = 0; p < 5; ++p)
            h.zero(p, q) = whole<R>((p * q + (5 + seed) * (p + q)) % 17 - 8) / R(3); // T, V
    const Mp2DensityMatrices<R> matrices(h.reference, h.problem, h.reduction);
    Mp2FrameDensities<R> d;
    for (const int s : {0, 1}) {
        d.spins.emplace_back(5, 5);
        for (Index q = 0; q < 5; ++q)
            for (Index p = 0; p <= q; ++p)
                d.spins.back()(p, q) = d.spins.back()(q, p) =
                    whole<R>((p + 3 * q + 7 * q * q + 5 * seed) % 23 - 11) / R(s == 0 ? 70 : 110);
    }
    DensityMatrix<R> two(2, 5, {3, 3});
    for (Index i = 0; i < two.values().size(); ++i)
        two.values()(i) = whole<R>((i * i + 17 * seed) % 211 - 105) / R(11);
    const posthf::detail::PackedReader<R> gamma(two);
    std::array<R, 3> pairs{};
    std::vector<R> plain; // every term, to be added in one sum
    for (const Index k : {0, 1, 2})
        for (Index s = 0; s < 5; ++s) {
            R over_q(0);
            for (Index q = 0; q < 5; ++q) {
                R over_r(0);
                for (Index r = 0; r < 5; ++r) {
                    R over_p(0);
                    for (Index p = 0; p < 5; ++p) {
                        plain.push_back(h.eri[place(p + 5 * (r + 5 * (q + 5 * s)))] *
                                        gamma(k, p, q, r, s) / R(k == 1 ? 1 : 2));
                        over_p +=
                            h.eri[place(p + 5 * (r + 5 * (q + 5 * s)))] * gamma(k, p, q, r, s);
                    }
                    over_r += over_p;
                }
                over_q += over_r;
            }
            pairs[place(k)] += over_q;
        }
    R one(0);
    for (std::size_t s = 0; s < 2; ++s) {
        R spin(0);
        for (Index q = 0; q < 5; ++q) {
            R column(0);
            for (Index p = 0; p < 5; ++p) {
                const R x = R(h.zero(p, q) + h.zero(p, q)) *
                            R(R(p == q && p < 3 ? 1 : 0) + d.spins[s](p, q));
                column += x;
                plain.push_back(x);
            }
            spin += column;
        }
        one += spin;
    }
    const R want = one + ((pairs[2] + pairs[0]) / R(2) + pairs[1]);
    R together(0);
    for (const R& x : plain)
        together += x;
    const auto values = matrices.check_two(relaxed, two, d, {}, {});
    check(values.energy == want, "by hand: order of the sums of the energy");

    // The trace and the sum with the Fock matrix in the same way, C being the unit matrix here.
    for (std::size_t s = 0; s < 2; ++s) {
        h.reference.spins[s].coefficients = Matrix<R>(5, 5);
        for (Index p = 0; p < 5; ++p)
            h.reference.spins[s].coefficients(p, p) = R(1);
        for (Index q = 0; q < 5; ++q)
            for (Index p = 0; p < 5; ++p)
                h.reference.spins[s].fock(p, q) =
                    whole<R>((p * q * q + 3 * p + static_cast<Index>(s)) % 19 - 7) / R(3);
    }
    for (Index q = 0; q < 5; ++q)
        for (Index p = 0; p < 5; ++p)
            h.unit_matrix(p, q) = whole<R>((p * p * q + 2 * p + 3 * q) % 13 - 5) / R(7); // S
    Mp2Densities<R> densities;
    for (const Matrix<R>& m : d.spins) {
        densities.correction.push_back(m.clone());
        densities.theta.emplace_back(5, 5);
    }
    const auto closed = [&](std::size_t s, const Matrix<R>& with) {
        R sum(0);
        for (Index q = 0; q < 5; ++q) {
            R column(0);
            for (Index p = 0; p < 5; ++p)
                column += d.spins[s](p, q) * with(p, q);
            sum += column;
        }
        return sum;
    };
    const auto records = matrices.check_one(densities, d.spins, {});
    check(records.size() == 3 && records[0].value == math::abs(closed(0, h.unit_matrix)) &&
              records[1].value == math::abs(closed(1, h.unit_matrix)) &&
              records[2].value == math::abs(R(closed(0, h.reference.spins[0].fock) +
                                              closed(1, h.reference.spins[1].fock))),
          "by hand: order of the sums of order one");
    return together != want;
}

template <RealScalar R> void by_hand() {
    Shares<R> shares;
    const Hand<R> h;
    const Mp2DensityMatrices<R> matrices(h.reference, h.problem, h.reduction);
    std::vector<Matrix<R>> none;
    none.emplace_back(5, 5);
    none.emplace_back(5, 5);
    const R x = R(3) / R(8);
    for (const std::size_t spin : {0U, 1U}) {
        auto t = scf_gradient::test::empty_amplitudes(h.reference, KeptAmplitudes::occupied);
        auto& block = t.amplitudes[spin];
        const auto put = [&](Index i, Index a, Index j, Index b, const R& value) {
            block.values(i + 3 * (a + 2 * (j + 3 * b))) = value;
        };
        put(1, 0, 2, 1, x);
        put(2, 0, 1, 1, R(-x));
        put(1, 1, 2, 0, R(-x));
        put(2, 1, 1, 0, x);
        const GivenScales scale(h.reference, std::span<const Matrix<R>>(none), t.amplitudes,
                                t.kept);
        const auto turned = matrices.rotate_amplitudes(t);
        const DensityMatrix<R> two = matrices.density_two(matrices.rotate_density(none), turned);
        const Index first = static_cast<Index>(spin) * 5;
        for (const auto& [p, q, thirds] :
             {std::tuple<Index, Index, int>{0, 1, 2}, {0, 2, -1}, {1, 2, 2}}) {
            const std::array<Index, 2> up{first + p, first + q}, down{first + 3, first + 4};
            shares.at_most("turns", R(two.element(up, down) - R(thirds) * x / R(3)),
                           R(scalar_traits<R>::epsilon() *
                             convert<R>(scale.two(spin, spin, p, q, 3, 4).scale())),
                           "by hand, spin " + std::to_string(spin));
        }
        // Nothing of this pair in the other spin.
        const Index other = 5 - first;
        check(two.element(std::array<Index, 2>{other, other + 1},
                          std::array<Index, 2>{other + 3, other + 4}) == R(0),
              "by hand: an amplitude of the other spin");
    }
    // The order i, j, a, b, on which the budgets rest: the same bits as four single turns.
    {
        auto t = scf_gradient::test::empty_amplitudes(h.reference, KeptAmplitudes::occupied);
        for (auto& block : t.amplitudes)
            for (Index i = 0; i < block.values.size(); ++i)
                block.values(i) = whole<R>(i * i % 53 - 26) / R(7);
        std::vector<Vector<R>> want;
        for (const auto& block : t.amplitudes) {
            AmplitudeBlock<R> own{block.extents, block.values.clone()};
            for (const std::size_t axis : {0U, 2U, 1U, 3U}) {
                const Index first = axis % 2 == 0 ? 0 : 3, size = axis % 2 == 0 ? 3 : 2;
                posthf::detail::turn_index<R>(
                    own, axis, h.reference.spins[0].rotation.block(first, first, size, size));
            }
            want.push_back(std::move(own.values));
        }
        const auto turned = matrices.rotate_amplitudes(t);
        for (std::size_t b = 0; b < 3; ++b)
            check(same_vector(turned.blocks[b].values, want[b]), "by hand: order of the turns");
    }
    // The triangle p >= q of (U D) U^T for both, as the design says: the other one differs in the
    // last place.
    {
        std::vector<Matrix<R>> d;
        int apart = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            d.emplace_back(5, 5);
            for (Index q = 0; q < 5; ++q)
                for (Index p = 0; p <= q; ++p)
                    d[s](p, q) = d[s](q, p) =
                        whole<R>((p + 3 * q + 7 * q * q) % 23 - 11) / R(s == 0 ? 7 : 11);
        }
        const auto got = matrices.rotate_density(d);
        for (std::size_t s = 0; s < 2; ++s) {
            using enum linalg::Transpose;
            const Matrix<R>& u = h.reference.spins[s].rotation;
            Matrix<R> half(5, 5), both(5, 5);
            linalg::multiply(none, none, R(1), u, d[s], R(0), half);
            linalg::multiply(none, transpose, R(1), half, u, R(0), both);
            for (Index q = 0; q < 5; ++q)
                for (Index p = q; p < 5; ++p) {
                    check(got.spins[s](p, q) == both(p, q) && got.spins[s](q, p) == both(p, q),
                          "by hand: the triangle of the turned D");
                    apart += both(p, q) != both(q, p);
                }
        }
        check(apart > 0, "by hand: both triangles are the same");
    }
    {
        // Several sets of numbers, since two orders can round to the same bits.
        int other = 0;
        for (Index seed = 0; seed < 16; ++seed)
            other += summation<R>(seed) ? 1 : 0;
        check(other > 6, "by hand: one long sum has the same bits");
    }
    // Each index alone, on a block with four different extents.
    AmplitudeBlock<R> block{{2, 3, 4, 5}, Vector<R>(120)};
    for (Index i = 0; i < 120; ++i)
        block.values(i) = whole<R>(i * i % 101);
    for (std::size_t axis = 0; axis < 4; ++axis) {
        const Index size = block.extents[axis];
        Matrix<R> turn(size, size);
        for (Index q = 0; q < size; ++q)
            for (Index p = 0; p < size; ++p)
                turn(p, q) = whole<R>(1 + p + 3 * q * q);
        AmplitudeBlock<R> got{block.extents, block.values.clone()};
        posthf::detail::turn_index<R>(got, axis, turn);
        for (Index b = 0; b < 5; ++b)
            for (Index j = 0; j < 4; ++j)
                for (Index a = 0; a < 3; ++a)
                    for (Index i = 0; i < 2; ++i) {
                        std::array<Index, 4> at{i, a, j, b};
                        R sum(0);
                        for (Index y = 0; y < size; ++y) {
                            std::array<Index, 4> from = at;
                            from[axis] = y;
                            sum += turn(at[axis], y) * block(from[0], from[1], from[2], from[3]);
                        }
                        check(got(i, a, j, b) == sum, "by hand: one index turned"); // integers
                    }
    }
    shares.print("turns by hand");
}

// ---- packed files ---------------------------------------------------------------------------

// A new directory for this process alone, removed at the end: two of these tests run side by side.
class OwnDirectory {
  public:
    OwnDirectory() {
        std::string name =
            (std::filesystem::temp_directory_path() / "mahoqc-density-matrices-XXXXXX").string();
        check(::mkdtemp(name.data()) != nullptr, "no directory for the files");
        path_ = name;
    }
    ~OwnDirectory() {
        std::error_code ignored;
        std::filesystem::remove_all(path_, ignored);
    }
    OwnDirectory(const OwnDirectory&) = delete;
    OwnDirectory& operator=(const OwnDirectory&) = delete;
    const std::filesystem::path& path() const { return path_; }

  private:
    std::filesystem::path path_;
};

// The writer of the library with the numbers of the model against the files that the verifier
// wrote from the text of the format alone: every byte, and the description.
template <RealScalar R> void packed_files(const Files& files, const std::filesystem::path& data) {
    const JsonValue& json = rt::named(files.matrices, "uhf-dropped");
    const MatrixCase<R> c(json, files.source(json));
    const FileMatrices<R> want = c.wanted(relaxed);
    const OwnDirectory own_directory;
    const std::filesystem::path& directory = own_directory.path();
    io::OutputOptions output;
    output.directory = directory;
    output.prefix = "uhf-dropped";
    const auto bytes = [](const std::filesystem::path& path) {
        std::ifstream in(path, std::ios::binary);
        check(in.good(), "no file " + path.string());
        return std::string(std::istreambuf_iterator<char>(in), {});
    };
    for (const Index order : {1, 2}) {
        DensityMatrix<R> density(order, c.model.n, {c.model.n_alpha, c.model.n_beta});
        for (Index k = 0; k <= order; ++k) {
            const auto& list = order == 2 ? want.two[place(k)] : want.one[k == 0 ? 1 : 0];
            check(density.block(k).size() == std::ssize(list), "packed: length of a block");
            for (Index i = 0; i < density.block(k).size(); ++i)
                density.block(k)(i) = list[place(i)];
        }
        const std::string quantity = "mp2_rdm" + std::to_string(order) + "_relaxed";
        const std::span<const R> all(density.values().data(), place(density.values().size()));
        const std::array<Index, 1> shape{density.values().size()};
        auto staged = io::stage_side_car<R>(std::span(&all, 1), shape, "dimensionless", quantity,
                                            output, io::SpinBlockPacking{order, c.model.n});
        staged.publish();
        const std::string file =
            "uhf-dropped." + quantity + (io::stored_in_binary_file<R>() ? ".bin" : ".txt");
        const std::string own = bytes(directory / file);
        check(!own.empty() && own == bytes(data / file), file + ": other bytes");
        const JsonValue* wanted = nullptr;
        for (const JsonValue& x : member(files.matrices, "side_cars").elements())
            if (member(x, "file").string_value() == file)
                wanted = &x;
        check(wanted != nullptr, file + ": no description");
        const JsonValue& found = staged.description();
        for (const char* key : {"unit", "element_type", "symmetry", "sha256", "file"})
            check(member(found, key).string_value() == member(*wanted, key).string_value(),
                  file + ": " + key);
        for (const char* key : {"order", "orbitals"})
            check(integer(member(member(found, "packing"), key)) ==
                      integer(member(member(*wanted, "packing"), key)),
                  file + ": " + key);
        check(rt::integers(member(found, "shape")) == rt::integers(member(*wanted, "shape")),
              file + ": shape");
        std::cout << file << ": " << own.size() << " bytes are those of the verifier\n";
    }
}

} // namespace

// Usage: test_density_matrices DATA GRADIENT RESPONSE ROHF-RESPONSE MODE TYPE [PART PARTS]
//        DATA: the directory of mp2-density-matrices.json; MODE: fixture, limits, scales, files,
//        singular TYPE: binary (all of them), binary32, binary64, binary128, 256, 512
int main(int argc, char** argv) {
    try {
        check(argc == 7 || argc == 9, "wrong arguments");
        const std::filesystem::path data = argv[1];
        const std::string_view mode = argv[5], type = argv[6];
        const std::size_t part = argc == 9 ? std::stoul(argv[7]) : 0,
                          parts = argc == 9 ? std::stoul(argv[8]) : 1;
        check(part < parts, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue matrices = io::read_json_file(data / "mp2-density-matrices.json"),
                        gradient = io::read_json_file(argv[2]),
                        closed = io::read_json_file(argv[3]), open = io::read_json_file(argv[4]);
        check(member(matrices, "format").string_value() == "mahoqc-mp2-density-matrices-reference",
              "not the fixture of this test");
        const Files files{matrices, gradient, closed, open};
        const auto run = [&]<RealScalar R>(std::type_identity<R>) {
            if (mode == "fixture") {
                Fixture<R>(files).run(part, parts);
            } else if (mode == "limits") {
                by_hand<R>();
                limits<R>(files);
            } else if (mode == "planted") {
                const std::array models{"rhf-residual", "uhf-3-2-core", "rohf-residual"};
                for (std::size_t i = part; i < models.size(); i += parts)
                    planted<R>(files, models[i]);
            } else if (mode == "scales") {
                scales_of_checks<R>(files);
            } else {
                check(mode == "singular", "wrong arguments");
                Singular<R>(files).run();
            }
        };
        if (mode == "files") {
            if (type == "binary")
                packed_files<Binary64>(files, data);
#if defined(MAHOQC_ENABLE_MPFR)
            else
                packed_files<MultiPrecision>(files, data);
#endif
            return 0;
        }
        if (type.starts_with("binary")) { // one of them, or all
            if (mode == "limits")
                plans();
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

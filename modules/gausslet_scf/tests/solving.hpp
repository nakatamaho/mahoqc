#pragma once
#include "live_memory.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"
#include "numbers.hpp"
#include "stability.hpp"

#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// Commands of the probe for the solver (part B). Orbitals have names and stay in the probe, so
// that those of full systems need not be exchanged as text.

namespace mahoqc::gausslet_scf::testing {

template <RealScalar Real, RealScalar Work> class Solving {
    using Matrix = linalg::Matrix<Real>;
    using View = linalg::ConstMatrixView<Real>;
    using Factors = ProductFactors<Real, Work>;

  public:
    // False for the name of another command.
    bool command(const std::string& name, const Factors* factors,
                 const std::optional<system::Molecule<Real>>& molecule) {
        if (name == "solve") {
            solve(checked(factors), molecule.value());
        } else if (name == "start") {
            start(checked(factors));
        } else if (name == "turn") {
            turn();
        } else if (name == "orbitals") {
            const Matrix* c = find(word());
            std::cout << name << ' ' << (c != nullptr ? c->columns() : 0);
            if (c != nullptr)
                put(*c);
        } else if (name == "distance") {
            const Matrix &a = at(word()), &b = at(word());
            const Real result = distance<Real>(a.view(), b);
            std::cout << name;
            put(result);
        } else if (name == "odd") {
            odd(checked(factors).plan());
        } else if (name == "rose") {
            const Real now = number<Real>(), before = number<Real>();
            std::cout << name << ' '
                      << gausslet_scf::detail::energy_rose(now, before, number<Real>());
        } else if (name == "allowance") { // of the solver, from the noise of two energies
            const Real now = number<Real>(), before = number<Real>();
            std::cout << name;
            put(gausslet_scf::detail::energy_allowance(now, before));
        } else if (name == "noise") { // of an energy with these parts after so many roundings
            const Index roundings = count();
            const EnergyParts<Real> e = read_parts();
            std::cout << name;
            put(gausslet_scf::detail::EnergyTest<Real, Work>{roundings}.noise(e));
        } else if (name == "risen") { // the whole test for two energies
            const Index roundings = count();
            const EnergyParts<Real> now = read_parts(), before = read_parts();
            std::cout << name << ' '
                      << gausslet_scf::detail::EnergyTest<Real, Work>{roundings}.rose(now, before);
        } else if (name == "small") {
            small();
        } else if (name == "workspace") { // numbers that the eigensolver asks for, by the order
            const Index most = count();
            std::cout << name;
            for (Index order = 1; order <= most; ++order)
                std::cout << ' ' << linalg::symmetric_eigen_workspace<Real>(order);
        } else if (name == "curvature") {
            curvature(checked(factors));
        } else if (name == "displace") {
            const std::string made = word(), from = word();
            const Real length = number<Real>();
            Matrix c = at(from).clone();
            const Matrix& d = at(from + "-lowest");
            for (Index a = 0; a < c.columns(); ++a)
                for (Index i = 0; i < c.rows(); ++i)
                    c(i, a) += length * d(i, a);
            orbitals_[made] = std::move(c);
            std::cout << name;
        } else if (name == "save" || name == "load") {
            const std::string which = word(), path = word();
            if (name == "load")
                orbitals_[which] = load(path);
            else if (const Matrix* c = find(which)) // without a solution there is no file
                save(*c, path);
            std::cout << name;
        } else {
            return false;
        }
        return true;
    }

    // The orbitals of this name, or nothing if there was no solution.
    const Matrix* find(const std::string& name) const {
        const auto found = orbitals_.find(name);
        return found == orbitals_.end() ? nullptr : &found->second;
    }

  private:
    static const Factors& checked(const Factors* factors) {
        if (factors == nullptr)
            throw std::runtime_error("Probe without factors");
        return *factors;
    }
    const Matrix& at(const std::string& name) const { return orbitals_.at(name); }

    static EnergyParts<Real> read_parts() {
        EnergyParts<Real> e{};
        for (Real* part : {&e.nuclear, &e.one_electron, &e.kinetic, &e.coulomb, &e.exchange})
            *part = number<Real>();
        return e;
    }

    static void put_optional(const std::optional<Real>& x) {
        if (x)
            put(*x);
        else
            std::cout << " -";
    }

    static ClosedShellRequest<Real> read_request(Matrix& given,
                                                 const std::map<std::string, Matrix>& stored) {
        ClosedShellRequest<Real> r{
            std::vector<StartFunction<Real>>(), Real(0), Real(0), 0, 0, false, 0};
        const std::string kind = word();
        if (kind == "functions") {
            std::vector<StartFunction<Real>> functions(static_cast<std::size_t>(count(0, 1000)));
            for (StartFunction<Real>& f : functions) {
                f.nucleus = count();
                f.exponent = number<Real>();
            }
            r.start = std::move(functions);
        } else if (kind == "stored") {
            r.start = stored.at(word()).view();
        } else {
            given = read_matrix<Real>();
            r.start = std::as_const(given).view();
        }
        r.residual = number<Real>();
        r.least_shift = number<Real>();
        r.vectors = count();
        r.updates = count();
        r.rounding = count(0, 1) == 1;
        r.bytes = count();
        return r;
    }

    // A refusal is written with the bytes of the largest allocation before it, -1 if they are not
    // counted.
    void solve(const Factors& factors, const system::Molecule<Real>& molecule) {
        const std::string name = word();
        Matrix given;
        const ClosedShellRequest<Real> request = read_request(given, orbitals_);
        begin_largest_allocation();
        const Index begin = begin_peak();
        const auto clock = std::chrono::steady_clock::now();
        try {
            ClosedShell<Real, Work> x = solve_closed_shell(factors, molecule, request);
            const Index peak = peak_since(begin).value_or(-1);
            const std::chrono::steady_clock::duration time =
                std::chrono::steady_clock::now() - clock;
            const Index milliseconds =
                std::chrono::duration_cast<std::chrono::milliseconds>(time).count();
            const ClosedShellSizes s = closed_shell_sizes(
                factors.plan(), gausslet_scf::detail::line_of(factors), molecule, request);
            std::cout << "solve done " << milliseconds << ' ' << peak;
            for (const Index v : {s.occupied, s.vectors, s.integrals, s.small_problem, s.history,
                                  s.rounding, s.records, s.total})
                std::cout << ' ' << v;
            put_solution(x);
            orbitals_.erase(name); // the start, or an older solution
            if (x.solution)
                orbitals_[name] = std::move(x.solution->orbitals);
        } catch (const Error& e) {
            const Index bytes = largest_allocation().value_or(-1);
            orbitals_.erase(name);
            std::cout << "solve refused " << bytes << ' ' << to_string(e.kind()) << ' ' << e.what();
        }
    }

    // The small problem alone, by `scf` as the solver calls it in the first update, for h and
    // integrals that are zero but for (pp|rr) = v_pr. Written are the iterations, the longest
    // history of the extrapolation, the pairs that left it because it was full, the bytes in use
    // but for the integrals (-1 if they are not counted), and their upper value.
    static void small() {
        const Index occupied = count();
        const Real threshold = number<Real>();
        const Matrix given = read_matrix<Real>(), v = read_matrix<Real>();
        const Index m = given.rows();
        std::vector<Real> integrals(static_cast<std::size_t>(m * m * m * m), Real(0));
        for (Index r = 0; r < m; ++r)
            for (Index p = 0; p < m; ++p)
                integrals[static_cast<std::size_t>(p + m * (p + m * (r + m * r)))] = v(p, r);
        const Index begin = begin_peak();
        const Matrix one_body = given.clone(), zero(m, m);
        Matrix unit(m, m);
        for (Index p = 0; p < m; ++p)
            unit(p, p) = Real(1);
        const scf::ScfProblem<Real> problem{std::as_const(unit).view(),
                                            one_body.view(),
                                            zero.view(),
                                            std::span<const Real>(integrals),
                                            {m, m, m, m},
                                            occupied,
                                            occupied,
                                            Real(0)};
        scf::ScfOptions<Real> options = scf::default_options<Real>();
        options.max_iterations = gausslet_scf::detail::small_iterations;
        options.orbital_gradient = threshold;
        const scf::ScfResult<Real> x = scf::solve<Real>(problem, options);
        const Index peak = peak_since(begin).value_or(-1);
        Index longest = 0, evicted = 0;
        for (const scf::Iteration<Real>& row : x.history) {
            longest = std::max(longest, row.diis_vectors);
            evicted += row.diis_evicted;
        }
        std::cout << "small " << x.history.size() << ' ' << longest << ' ' << evicted << ' ' << peak
                  << ' ' << gausslet_scf::detail::small_problem_bytes<Real>(m);
    }

    static void put_solution(const ClosedShell<Real, Work>& x) {
        const std::array<const char*, 3> outcomes{"converged", "limit_reached", "stalled"};
        const std::array<const char*, 4> reasons{"small_problem", "orthonormality", "energy_rise",
                                                 "no_direction"};
        std::cout << ' ' << outcomes.at(static_cast<std::size_t>(x.outcome)) << ' '
                  << (x.reason ? reasons.at(static_cast<std::size_t>(*x.reason)) : "-") << ' '
                  << x.applications.one_body << ' ' << x.applications.interaction << ' '
                  << x.rounding_applications.one_body << ' ' << x.rounding_applications.interaction
                  << ' ' << x.history.size();
        for (const ClosedShellUpdate<Real>& row : x.history) {
            std::cout << ' ' << row.vectors << ' ' << row.restarted << ' ' << row.accepted;
            for (const auto* v :
                 {&row.occupied, &row.empty, &row.energy, &row.residual, &row.inside, &row.noise})
                put_optional(*v);
        }
        std::cout << ' ' << x.solution.has_value();
        if (!x.solution)
            return;
        const ClosedShellSolution<Real, Work>& s = *x.solution;
        const EnergyParts<Real>& e = s.energy;
        for (const Real& v : {e.nuclear, e.one_electron, e.kinetic, e.coulomb, e.exchange,
                              e.total(), s.residual, s.convergence})
            put(v);
        put(s.defect);
        for (const Work& v :
             {s.errors.kinetic, s.errors.attraction, s.errors.metric, s.errors.interaction,
              s.errors.weights, s.errors.orthonormality, s.errors.arrays()})
            put(v);
        for (const auto* v : {&s.rounding.energy, &s.rounding.residual})
            if (*v)
                put(**v);
            else
                std::cout << " -";
        put(s.epsilon);
    }

    // Columns w (s0 + s.r) (1 + a.r + (b.r)^2) exp(-z |r|) at the sites, r from the nucleus.
    void start(const Factors& factors) {
        const std::string name = word();
        const auto& plan = factors.plan();
        const Index nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
        Matrix result(plan.sizes().functions, count(1, 100));
        for (Index k = 0; k < result.columns(); ++k) {
            const auto nucleus = static_cast<std::size_t>(count(0, 100));
            const Real exponent = number<Real>(), constant = number<Real>();
            std::array<std::array<Real, 3>, 3> forms; // s, a, b
            for (auto& form : forms)
                for (Real& x : form)
                    x = number<Real>();
            for (Index i = 0; i < result.rows(); ++i) {
                const std::array<Index, 3> site{i % nx, i / nx % ny, i / nx / ny};
                Real weight(1), square(0);
                std::array<Real, 3> value{Real(0), Real(0), Real(0)};
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const auto j = static_cast<std::size_t>(site[axis]);
                    const Real x =
                        factors.axis(axis).sites[j].value - plan.positions().at(nucleus)[axis];
                    weight *= factors.axis(axis).weights[j];
                    square += x * x;
                    for (std::size_t f = 0; f < 3; ++f)
                        value[f] += forms[f][axis] * x;
                }
                result(i, k) = weight * Real(constant + value[0]) *
                               Real(1 + value[1] + value[2] * value[2]) *
                               math::exp(Real(-exponent * math::sqrt(square)));
            }
        }
        orbitals_[name] = std::move(result);
        std::cout << "start";
    }

    // Normalized columns times the reflection 1 - 2 v v^T / v.v.
    void turn() {
        const std::string made = word(), from = word();
        Matrix x = at(from).clone();
        const std::vector<Real> v = numbers<Real>();
        if (gausslet::detail::size(v.size()) != x.columns())
            throw std::runtime_error("Reflection of the wrong length");
        Real length(0);
        for (const Real& y : v)
            length += y * y;
        for (Index a = 0; a < x.columns(); ++a) {
            const Real norm =
                gausslet_scf::detail::norm<Real>(std::as_const(x).block(0, a, x.rows(), 1));
            for (Index i = 0; i < x.rows(); ++i)
                x(i, a) /= norm;
        }
        for (Index i = 0; i < x.rows(); ++i) {
            Real part(0);
            for (Index a = 0; a < x.columns(); ++a)
                part += x(i, a) * v[static_cast<std::size_t>(a)];
            for (Index a = 0; a < x.columns(); ++a)
                x(i, a) -= 2 * part / length * v[static_cast<std::size_t>(a)];
        }
        orbitals_[made] = std::move(x);
        std::cout << "turn";
    }

    // Norm of the odd part of all orbitals for x and for y, whose sites must be symmetric. It is
    // zero only if every orbital is even. The space alone does not tell: it is its own mirror
    // image for an odd orbital, too.
    void odd(const gausslet_product::ProductPlan<Real, Work>& plan) {
        const Matrix& c = at(word());
        const Index nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
        std::cout << "odd";
        for (std::size_t axis = 0; axis < 2; ++axis) {
            Matrix part(c.rows(), c.columns());
            for (Index i = 0; i < c.rows(); ++i) {
                std::array<Index, 3> s{i % nx, i / nx % ny, i / nx / ny};
                s[axis] = plan.axes()[axis].size() - 1 - s[axis];
                for (Index a = 0; a < c.columns(); ++a)
                    part(i, a) = (c(i, a) - c(s[0] + nx * (s[1] + ny * s[2]), a)) / 2;
            }
            put(gausslet_scf::detail::norm<Real>(part));
        }
    }

    // From several starts, each the sum of three parts for every orbital. The first is the orbital
    // times v.(1, x, y, z, xy, xz, yz, xyz, r^2). The others do not know the orbital and have the
    // norm one: the product over the axes of (1 + w1 x + w2 x^2 + w3 x^3) exp(-2 x^2), and noise,
    // an independent number between -1 and 1 for every site. The smooth parts share blind
    // directions, also inside one sector of the reflections; the noise has none in common with
    // them. Coefficients and the seed of the noise are read. The lowest vector is kept.
    void curvature(const Factors& factors) {
        const std::string name = word();
        const Matrix& c = at(name);
        const Index starts = count(1, 10), limit = count(1, 100);
        const Real tolerance = number<Real>();
        std::mt19937_64 noise(static_cast<std::uint64_t>(count()));
        std::vector<Matrix> all;
        const auto& plan = factors.plan();
        const Index nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
        for (Index k = 0; k < starts; ++k) {
            Matrix &d = all.emplace_back(c.rows(), c.columns()), other(c.rows(), 2);
            for (Index a = 0; a < c.columns(); ++a) {
                std::array<Real, 9> v;
                std::array<std::array<Real, 3>, 3> w;
                for (Real& x : v)
                    x = number<Real>();
                for (auto& axis : w)
                    for (Real& x : axis)
                        x = number<Real>();
                for (Index i = 0; i < c.rows(); ++i) {
                    const std::array<Index, 3> site{i % nx, i / nx % ny, i / nx / ny};
                    // In units of ten sites, so that declared factors without positions serve too.
                    std::array<Real, 3> x;
                    Real square(0);
                    other(i, 0) = Real(1);
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        const Real y =
                            math::from_integer<Real>(site[axis] - plan.axes()[axis].size() / 2) /
                            10;
                        x[axis] = y;
                        square += y * y;
                        const auto& u = w[axis];
                        other(i, 0) *= Real(1 + y * Real(u[0] + y * Real(u[1] + y * u[2])));
                    }
                    other(i, 0) *= math::exp(Real(-2 * square));
                    d(i, a) = c(i, a) *
                              Real(v[0] + v[1] * x[0] + v[2] * x[1] + v[3] * x[2] +
                                   v[4] * x[0] * x[1] + v[5] * x[0] * x[2] + v[6] * x[1] * x[2] +
                                   v[7] * x[0] * x[1] * x[2] + v[8] * square);
                    // 21 bits, which every type has.
                    other(i, 1) = math::from_integer<Real>(static_cast<Index>(noise() >> 43)) /
                                      math::from_integer<Real>(Index(1) << 20) -
                                  1;
                }
                for (Index part = 0; part < 2; ++part) {
                    const Real norm = gausslet_scf::detail::norm<Real>(
                        std::as_const(other).block(0, part, c.rows(), 1));
                    for (Index i = 0; i < c.rows(); ++i)
                        d(i, a) += other(i, part) / norm;
                }
            }
        }
        std::optional<Curvature<Real>> best;
        std::cout << "curvature";
        for (Matrix& d : all) {
            Curvature<Real> x = lowest_curvature(factors, c.view(), std::move(d), limit, tolerance);
            put(x.value);
            put(x.residual);
            std::cout << ' ' << x.steps;
            if (!best || x.value < best->value)
                best = std::move(x);
        }
        orbitals_[name + "-lowest"] = std::move(best->vector);
    }

    static void save(const Matrix& x, const std::string& path) {
        if constexpr (std::is_trivially_copyable_v<Real>) {
            std::ofstream file(path, std::ios::binary);
            const std::array<Index, 2> shape{x.rows(), x.columns()};
            file.write(reinterpret_cast<const char*>(shape.data()), sizeof shape);
            file.write(reinterpret_cast<const char*>(x.data()),
                       static_cast<std::streamsize>(sizeof(Real)) * x.rows() * x.columns());
            if (!file.flush())
                throw std::runtime_error("Orbitals not written");
        }
    }
    static Matrix load(const std::string& path) {
        Matrix result;
        if constexpr (std::is_trivially_copyable_v<Real>) {
            std::ifstream file(path, std::ios::binary);
            std::array<Index, 2> shape{0, 0};
            file.read(reinterpret_cast<char*>(shape.data()), sizeof shape);
            if (!file || shape[0] < 1 || shape[0] > 1 << 20 || shape[1] < 1 || shape[1] > 100)
                throw std::runtime_error("Orbitals not read");
            result = Matrix(shape[0], shape[1]);
            file.read(reinterpret_cast<char*>(result.data()),
                      static_cast<std::streamsize>(sizeof(Real)) * shape[0] * shape[1]);
            if (!file)
                throw std::runtime_error("Orbitals not read");
        }
        return result;
    }

    std::map<std::string, Matrix> orbitals_;
};

} // namespace mahoqc::gausslet_scf::testing

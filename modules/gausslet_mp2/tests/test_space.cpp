#include "gausslet_data.hpp"
#include "live_memory.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_mp2/active_space.hpp"
#include "mahoqc/gausslet_mp2/remainder.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/posthf/mp2.hpp"
#include "numbers.hpp"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <type_traits>

// Probe of the virtual space, of the energy in it (G5, part A), of the step in the whole space and
// of the arrays of the active space (part B). It reads output documents of mahoqc-gausslet-scf and
// commands with exact dyadics and writes numbers of production only. tools/symbolic/mp2_gausslet.py
// owns every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_mp2;
using gausslet_scf::testing::count;
using gausslet_scf::testing::number;
using gausslet_scf::testing::numbers;
using gausslet_scf::testing::put;
using gausslet_scf::testing::word;

// No view on factors that end with the statement.
template <class Real>
concept Kept = std::is_constructible_v<Reference<Real, Real>, const ProductFactors<Real, Real>&,
                                       linalg::ConstMatrixView<Real>, Index, const Real&> &&
               !std::is_constructible_v<Reference<Real, Real>, ProductFactors<Real, Real>,
                                        linalg::ConstMatrixView<Real>, Index, const Real&>;
static_assert(Kept<Binary64>);
// The same for the step, which is a view on three objects.
template <class Reference, class Space, class Energy>
concept Steps = std::is_constructible_v<Remainder<Binary64, Binary64>, Reference, Space, Energy>;
using R = const Reference<Binary64, Binary64>;
using X = const VirtualSpace<Binary64, Binary64>;
using E = const SpaceEnergy<Binary64>;
static_assert(Steps<R&, X&, E&> && !Steps<R, X&, E&> && !Steps<R&, X, E&> && !Steps<R&, X&, E> &&
              !Steps<R, X, E>);

// Test values of the random signs, docs/design/gausslet-mp2.md#random-signs, from integers of
// Python. The first is also the first number of SplitMix64 for the seed 1234567.
static_assert(gausslet_mp2::detail::chained(0, 1234567) == 6457827717110365317U);
static_assert(gausslet_mp2::detail::chained(gausslet_mp2::detail::chained(0, 1), 0) ==
              6791897765849424158U);

template <RealScalar Real, RealScalar Work> class Probe {
  public:
    void run() {
        for (std::string name; std::cin >> name;) {
            try {
                command(name);
            } catch (const Error& e) {
                std::string rest;
                std::getline(std::cin, rest);
                std::cout << "error " << to_string(e.kind()) << ' ' << e.what();
            }
            std::cout << std::endl;
        }
    }

  private:
    using Matrix = linalg::Matrix<Real>;
    using Vector = linalg::Vector<Real>;
    using Factors = ProductFactors<Real, Work>;

    using Data = gausslet_product::HamiltonianData<Real, Work>;

    static void set_size(gausslet::Quadrature<Work>& record, const Work& largest,
                         const Work& scale) {
        record.rounding = record.rounding + math::convert<Work>(scalar_traits<Real>::epsilon());
        record.largest = largest;
        record.scale = scale;
    }
    // Adds a constant to the kinetic energy of every distinct axis, so F gets a multiple of the
    // identity. The records and fields of the data must belong to the new arrays.
    static void shift(Data& data, const Real& value) {
        for (auto& set : data.sets) {
            auto& x = set.kinetic;
            for (Index i = 0; i < x.size; ++i)
                x.values[static_cast<std::size_t>(i * (x.size + 1))] += value;
            Real largest(0);
            for (const Real& v : x.values)
                largest = math::max(largest, Real(math::abs(v)));
            set_size(x.records[0], math::convert<Work>(largest), math::convert<Work>(largest));
        }
    }
    // Takes the attraction by the nuclei at one place of the z axis away.
    static void mute(Data& data, Index place) {
        auto& x = data.sets[static_cast<std::size_t>(data.axes[2].set)].gaussian;
        const Index one = x.size * x.size;
        for (Index q = 0; q < x.exponents; ++q) {
            const Index k = q + x.exponents * place;
            for (Index i = 0; i < one; ++i)
                x.values[static_cast<std::size_t>(i + one * k)] = Real(0);
            set_size(x.records[static_cast<std::size_t>(k)], Work(0), Work(1) / (1 << 20));
        }
    }
    // The error fields of the changed arrays, by the formulas of `one_body_errors`.
    static void renew_errors(Data& data, const gausslet_product::ProductPlan<Real, Work>& plan) {
        using namespace gausslet_product::detail;
        Work kinetic(0), attraction(0);
        std::array<Work, 3> defect, size;
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& set = data.sets[static_cast<std::size_t>(data.axes[i].set)];
            size[i] = math::from_integer<Work>(set.kinetic.size);
            defect[i] = overlap_defect(set.overlap);
            kinetic += size[i] * element_error(set.kinetic.records[0]);
        }
        for (Index q = 0; q < plan.terms(); ++q)
            for (std::size_t a = 0; a < plan.charges().size(); ++a) {
                std::array<Work, 3> norm, error;
                for (std::size_t i = 0; i < 3; ++i) {
                    const auto& x = data.sets[static_cast<std::size_t>(data.axes[i].set)].gaussian;
                    const Index place = plan.axes()[i].projection[a];
                    Work trace(0);
                    for (Index k = 0; k < x.size; ++k)
                        trace += math::convert<Work>(x(k, k, q, place));
                    error[i] =
                        size[i] *
                        element_error(x.records[static_cast<std::size_t>(q + x.exponents * place)]);
                    norm[i] =
                        math::min(Work(1 + defect[i]), Work(math::max(trace, Work(0)) + error[i])) +
                        error[i];
                }
                attraction += times(
                    Work(math::from_integer<Work>(plan.charges()[a]) *
                         math::convert<Work>(plan.sum().weights[static_cast<std::size_t>(q)])),
                    product_error(norm, error));
            }
        data.errors.one_body.kinetic = upper(kinetic);
        data.errors.one_body.attraction = upper(attraction);
    }

    void read(const std::filesystem::path& path, const Real& constant = Real(0)) {
        std::ostringstream text;
        text << std::ifstream(path, std::ios::binary).rdbuf();
        const io::JsonValue document = io::parse_json(text.str());
        const auto member = [](const io::JsonValue& x, const char* key) -> const io::JsonValue* {
            const io::JsonValue* found = x.find(key);
            if (found == nullptr)
                throw std::runtime_error(std::string("No member ") + key);
            return found;
        };
        const io::JsonValue* results = member(document, "results");
        Data data = app::read_hamiltonian<Real, Work>(*member(*results, "hamiltonian"),
                                                      "hamiltonian", path.parent_path());
        if (constant != 0 || muted_) {
            const auto plan = gausslet_product::rebuild_factors(data).plan();
            if (muted_)
                mute(data, 1);
            else
                shift(data, constant);
            renew_errors(data, plan);
        }
        remainder_.reset();
        reference_.reset();
        factors_ =
            std::make_unique<const Factors>(gausslet_product::rebuild_factors(std::move(data)));
        const io::ArrayData<Real> x = io::read_array<Real>(
            *member(*member(*member(*results, "orbitals"), "spatial"), "coefficients"),
            "coefficients", path.parent_path(), "dimensionless");
        orbitals_ = Matrix(x.shape.at(0), x.shape.at(1));
        for (Index a = 0; a < orbitals_.columns(); ++a)
            for (Index i = 0; i < orbitals_.rows(); ++i)
                orbitals_(i, a) = x.values[static_cast<std::size_t>(i + orbitals_.rows() * a)];
    }

    // Two occupied orbitals turned into one another by the angle with the cosine 3/5.
    void turn(Index a, Index b) {
        const Real cosine = Real(3) / Real(5), sine = Real(4) / Real(5);
        for (Index i = 0; i < orbitals_.rows(); ++i) {
            const Real x = orbitals_(i, a), y = orbitals_(i, b);
            orbitals_(i, a) = cosine * x - sine * y;
            orbitals_(i, b) = sine * x + cosine * y;
        }
    }

    std::vector<FunctionShell<Real>> read_shells() const {
        std::vector<FunctionShell<Real>> shells;
        for (Index k = count(0, 100); k > 0; --k) {
            const Index nucleus = count(), l = count();
            shells.push_back({nucleus, static_cast<int>(l), numbers<Real>()});
        }
        return shells;
    }
    Matrix read_columns() const {
        const Index columns = count(0, 1 << 12);
        Matrix x(orbitals_.rows(), columns);
        for (Index a = 0; a < columns; ++a)
            for (Index i = 0; i < x.rows(); ++i)
                x(i, a) = number<Real>();
        return x;
    }
    void append(const Matrix& x) {
        Matrix all(orbitals_.rows(), functions_.columns() + x.columns());
        for (Index a = 0; a < all.columns(); ++a)
            for (Index i = 0; i < all.rows(); ++i)
                all(i, a) =
                    a < functions_.columns() ? functions_(i, a) : x(i, a - functions_.columns());
        functions_ = std::move(all);
    }

    const Reference<Real, Work>& reference() const { return reference_.value(); }

    // The present space, its energy and, if asked for, F x_a, the pair integrals and the
    // amplitudes.
    void put_space(bool all) {
        remainder_.reset();
        energy_ = space_energy(reference(), space_);
        std::cout << ' ' << space_.size();
        put(space_.gap);
        put(space_.defect);
        for (Index a = 0; a < space_.size(); ++a)
            put(space_.levels(a));
        std::cout << ' ' << energy_.pairs.size();
        for (const auto& pair : energy_.pairs) {
            std::cout << ' ' << pair.i << ' ' << pair.j;
            put(pair.singlet);
            put(pair.triplet);
        }
        for (const Real& x : {energy_.opposite_spin, energy_.same_spin, energy_.correlation})
            put(x);
        put(space_.vectors);
        std::cout << ' ' << all;
        if (!all)
            return;
        put(space_.image);
        for (const Matrix& g : space_.integrals)
            put(g);
        for (const Matrix& t : energy_.amplitudes)
            put(t);
    }

    void cut(bool all, const std::string& kind) {
        const NaturalOrbitals<Real> natural = natural_orbitals(energy_);
        const Index most = kind == "count" ? count() : count_by_occupation(natural, number<Real>());
        space_ = natural_space(reference(), space_, natural, most);
        std::cout << "cut " << natural.occupations.size();
        for (Index p = 0; p < natural.occupations.size(); ++p)
            put(natural.occupations(p));
        put_space(all);
    }

    // The present space as the active one, with the occupied orbitals, as the basis of `scf` and of
    // `posthf::mp2`: S = 1, h and (pq|rs), GMP-EQ-012.
    void put_posthf() const {
        const Index occupied = reference().occupied();
        const ActiveHamiltonian<Real> active = active_hamiltonian(reference(), space_);
        const Index m = active.size();
        Matrix unit(m, m), zero(m, m);
        std::vector<Real> integrals;
        for (Index p = 0; p < m; ++p)
            unit(p, p) = Real(1);
        for (Index x = 0; x < m * m * m * m; ++x)
            integrals.push_back(active(x % m, x / m % m, x / m / m % m, x / m / m / m));
        const scf::ScfProblem<Real> problem{unit.view(),
                                            active.one_body.view(),
                                            std::as_const(zero).view(),
                                            std::span<const Real>(integrals),
                                            {m, m, m, m},
                                            occupied,
                                            occupied,
                                            Real(0)};
        const auto options = scf::default_options<Real>();
        scf::ScfGuess<Real> guess{Matrix(m, occupied)};
        for (Index a = 0; a < occupied; ++a)
            guess.occupied(a, a) = Real(1);
        const auto solved = scf::solve<Real>(problem, options, guess);
        const auto result = posthf::mp2<Real>({problem, solved, options}, {reference().frozen()});
        std::cout << "posthf " << m;
        for (const Real& x : {result.opposite_spin, result.same_spin, result.correlation})
            put(x);
        for (Index a = 0; a < occupied; ++a)
            put(solved.coefficients.column(a));
    }

    // The whole order of work once, with both cuts or without: planned bytes and those in use.
    void put_memory() {
        const std::vector<FunctionShell<Real>> shells = read_shells();
        const Index frozen = count(), first = count(), second = count();
        remainder_.reset();
        reference_.reset();
        space_ = {};
        energy_ = {};
        functions_ = Matrix();
        const Index begin = begin_peak();
        Index given = 0;
        {
            const Reference<Real, Work> determinant(*factors_, orbitals_.view(), frozen, Real(1));
            Matrix x = sampled_functions(*factors_, shells);
            given = x.columns();
            VirtualSpace<Real, Work> space = virtual_space(determinant, std::move(x)).space;
            SpaceEnergy<Real> energy = space_energy(determinant, space);
            for (const Index size : {first, second})
                if (size > 0) {
                    const auto natural = natural_orbitals(energy);
                    space = natural_space(determinant, space, natural, size);
                    energy = space_energy(determinant, space);
                }
        }
        const std::optional<Index> peak = peak_since(begin);
        const auto some = [](Index x) { return x > 0 ? std::optional(x) : std::nullopt; };
        const SpaceSizes sizes = space_sizes(factors_->plan(), orbitals_.columns(), frozen, given,
                                             some(first), some(second));
        std::cout << "memory " << peak.value_or(-1) << ' ' << sizes.total << ' ' << sizes.vectors
                  << ' ' << sizes.integrals << ' ' << sizes.matrices << ' ' << sizes.records;
    }

    Remainder<Real, Work>& step() {
        if (!remainder_)
            remainder_.emplace(reference(), space_, energy_);
        return *remainder_;
    }
    static void put_sample(const StepSample<Real>& x) {
        for (const auto& pair : x.pairs) {
            std::cout << ' ' << pair.i << ' ' << pair.j;
            for (const auto* values : {&pair.b, &pair.a})
                for (const Real& value : *values)
                    put(value);
        }
        put(x.b);
        put(x.a);
    }
    static void put_lowering(const Lowering<Real>& x) {
        put(x.theta);
        put(x.mean);
        put(x.deviation);
        std::cout << ' ' << x.samples.size();
        for (const auto& sample : x.samples)
            put_sample(sample);
    }
    // The first step for theta = 0, else the second one after a first one of this length.
    PairImages<Real> images(const Vector& z, const Real& theta) {
        return theta == 0 ? step().first_step(z.view()) : step().second_step(z.view(), theta);
    }
    // The traces of all unit vectors, added.
    void put_exact(const Real& theta) {
        StepSample<Real> total{};
        for (Index k = 0; k < orbitals_.rows(); ++k) {
            Vector z(orbitals_.rows());
            z(k) = Real(1);
            const StepSample<Real> x = step().traces(images(z, theta));
            if (k == 0) {
                total = x;
                continue;
            }
            for (std::size_t p = 0; p < x.pairs.size(); ++p)
                for (std::size_t spin = 0; spin < 2; ++spin) {
                    total.pairs[p].b[spin] += x.pairs[p].b[spin];
                    total.pairs[p].a[spin] += x.pairs[p].a[spin];
                }
            total.b += x.b;
            total.a += x.a;
        }
        put_sample(total);
    }

    void step_command(const std::string& name) {
        const auto set = [] { return static_cast<VectorSet>(count(0, 2)); };
        const auto seed = [] { return static_cast<std::uint64_t>(std::stoull(word())); };
        if (name == "signs") { // seed, set, vector, sites
            const auto s = seed();
            const auto which = set();
            const Index vector = count(-1, Index(1) << 41);
            const RandomSigns signs(s, which, vector);
            const Index sites = count();
            std::cout << name << ' ';
            for (Index k = 0; k < sites; ++k)
                std::cout << (signs.negative(k) ? '-' : '+');
        } else if (name == "sum") {
            const auto& sum = step().sum();
            std::cout << name << ' ' << sum.exponents.size();
            for (const auto* x : {&sum.exponents, &sum.weights})
                for (const Real& value : *x)
                    put(value);
        } else if (name == "images") { // theta, seed, set, vector
            const Real theta = number<Real>();
            const auto s = seed();
            const auto which = set();
            const RandomSigns signs(s, which, count());
            Vector z(orbitals_.rows());
            for (Index k = 0; k < z.size(); ++k)
                z(k) = Real(signs.negative(k) ? -1 : 1);
            const PairImages<Real> x = images(z, theta);
            std::cout << name << ' ' << x.residual.columns();
            put(x.vector);
            put(x.residual);
            put(x.step);
            put_sample(step().traces(x));
        } else if (name == "exact") {
            const Real theta = number<Real>();
            std::cout << name;
            put_exact(theta);
        } else if (name == "lowering") { // number of the step, theta, seed, vectors
            const Index which = count(1, 2);
            const Real theta = number<Real>();
            const auto s = seed();
            const Index vectors = count();
            const Lowering<Real> x =
                which == 1 ? step().first(theta, s, vectors) : step().second(theta, s, vectors);
            std::cout << name;
            put_lowering(x);
        } else if (name == "scatter") { // theta, vectors, results; seeds from 1
            const Real theta = number<Real>();
            const Index vectors = count(), results = count();
            std::cout << name;
            for (Index k = 1; k <= results; ++k) {
                const auto x = step().first(theta, static_cast<std::uint64_t>(k), vectors);
                put(x.mean);
                put(x.deviation);
            }
        } else if (name == "step") { // seed, vectors, vectors of the second step
            const auto s = seed();
            const Index vectors = count(), more = count(-1, Index(1) << 41);
            const StepEnergy<Real> x =
                step_energy<Real, Work>(reference(), space_, energy_, {s, vectors, more});
            std::cout << name;
            for (const Real& value : {x.opposite_spin, x.same_spin, x.correlation, x.length.theta,
                                      x.length.inside, x.length.inside_limit})
                put(value);
            for (const auto& pair : x.pairs) {
                put(pair.singlet);
                put(pair.triplet);
            }
            std::cout << ' ' << x.length.samples.size();
            for (const auto& sample : x.length.samples)
                put_sample(sample);
            std::cout << ' ' << x.first.has_value() + x.second.has_value();
            for (const auto* lowering : {&x.first, &x.second})
                if (lowering->has_value())
                    put_lowering(**lowering);
            if (x.left())
                put(*x.left());
        } else if (name == "mix") { // the amplitudes transposed or given up
            const std::string how = word();
            for (Matrix& t : energy_.amplitudes)
                for (Index b = 0; b < t.columns(); ++b)
                    for (Index a = 0; a < t.rows(); ++a)
                        t(a, b) = how == "double" ? Real(2 * t(a, b)) : Real(0);
            std::cout << name;
        } else if (name == "active") {
            const ActiveHamiltonian<Real> x = active_hamiltonian(reference(), space_);
            std::cout << name << ' ' << x.size();
            put(x.one_body);
            std::cout << ' ' << x.two_body.size();
            for (const Real& value : x.two_body)
                put(value);
        } else if (name == "step-sizes") { // vectors for the mean and for the second step
            const Index vectors = count(), more = count(-1, Index(1) << 41);
            const StepSizes sizes =
                step_sizes(factors_->plan(), reference().occupied(), reference().frozen(),
                           space_.size(), {1, vectors, more});
            std::cout << name << ' ' << sizes.total;
        } else if (name == "step-memory") { // vectors for the mean and for the second step
            const Index vectors = count(), more = count();
            const StepRequest request{1, vectors, more};
            remainder_.reset();
            Index begin = begin_peak();
            step_energy<Real, Work>(reference(), space_, energy_, request);
            const std::optional<Index> step = peak_since(begin);
            begin = begin_peak();
            active_hamiltonian(reference(), space_);
            const std::optional<Index> active = peak_since(begin);
            const auto& plan = factors_->plan();
            std::cout << name << ' ' << step.value_or(-1) << ' '
                      << step_sizes(plan, reference().occupied(), reference().frozen(),
                                    space_.size(), request)
                             .total
                      << ' ' << active.value_or(-1) << ' '
                      << active_sizes(plan, reference().occupied(), space_.size()).total;
        } else {
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    void command(const std::string& name) {
        if (name == "read") {
            read(word());
            std::cout << name << ' ' << orbitals_.rows() << ' ' << orbitals_.columns();
        } else if (name ==
                   "shifted") { // with a constant in the kinetic energy of each distinct axis
            const std::string path = word();
            read(path, number<Real>());
            std::cout << name;
        } else if (name == "alone") { // one of two far atoms, the other one without its charge
            const std::string path = word();
            muted_ = true;
            read(path);
            muted_ = false;
            // The part of the occupied space at the first nucleus: the first or the second orbital
            // on the first half of the sites, whichever is larger there, projected on both.
            const Index half = orbitals_.rows() / 2;
            const Matrix inside =
                gausslet_mp2::detail::overlap<Real>(std::as_const(orbitals_).block(0, 0, half, 2),
                                                    std::as_const(orbitals_).block(0, 0, half, 2));
            const Index from = inside(0, 0) > inside(1, 1) ? 0 : 1;
            const Matrix one = gausslet_mp2::detail::product<Real>(std::as_const(orbitals_).view(),
                                                                   inside.block(0, from, 2, 1));
            const Real norm = gausslet_scf::detail::norm<Real>(one.view());
            orbitals_ = Matrix(one.rows(), 1);
            for (Index i = 0; i < one.rows(); ++i)
                orbitals_(i, 0) = one(i, 0) / norm;
            std::cout << name;
        } else if (name == "turn") {
            const Index a = count(), b = count();
            turn(a, b);
            std::cout << name;
        } else if (name == "orbitals") { // in place of those that were read
            orbitals_ = read_columns();
            std::cout << name;
        } else if (name == "reference") {
            const Index frozen = count(-1, 100);
            const Real limit = number<Real>();
            remainder_.reset();
            reference_.reset();
            reference_.emplace(*factors_, std::as_const(orbitals_).view(), frozen, limit);
            std::cout << name;
            put(reference().residual());
            for (Index a = 0; a < reference().occupied(); ++a)
                put(reference().levels()(a));
            put(reference().rotation());
            put(reference().orbitals());
            put(reference().potential().view());
        } else if (name == "functions") {
            const auto shells = read_shells();
            functions_ = sampled_functions(*factors_, shells);
            std::cout << name << ' ' << functions_.columns();
            put(functions_);
        } else if (name == "columns") { // more functions, as vectors
            append(read_columns());
            std::cout << name;
        } else if (name == "units") { // one function for each site alone
            functions_ = Matrix(orbitals_.rows(), orbitals_.rows());
            for (Index i = 0; i < orbitals_.rows(); ++i)
                functions_(i, i) = Real(1);
            std::cout << name;
        } else if (name == "space") {
            const bool all = count(0, 1) == 1;
            GivenSpace<Real, Work> given = virtual_space(reference(), functions_.clone());
            space_ = std::move(given.space);
            std::cout << name << ' ' << given.left_out.occupied << ' ' << given.left_out.dependent;
            put_space(all);
        } else if (name == "cut") {
            const bool all = count(0, 1) == 1;
            cut(all, word());
        } else if (name == "posthf") {
            put_posthf();
        } else if (name == "memory") {
            put_memory();
        } else if (name == "sizes") {
            const Index occupied = count(), frozen = count(), functions = count();
            const SpaceSizes sizes = space_sizes(factors_->plan(), occupied, frozen, functions,
                                                 std::nullopt, std::nullopt);
            std::cout << name << ' ' << sizes.total;
        } else {
            step_command(name);
        }
    }

    std::unique_ptr<const Factors> factors_;
    Matrix orbitals_, functions_;
    std::optional<Reference<Real, Work>> reference_;
    VirtualSpace<Real, Work> space_{};
    SpaceEnergy<Real> energy_{};
    std::optional<Remainder<Real, Work>> remainder_;
    bool muted_ = false;
};
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    // As the program without `numerics.threads`; the bits of a sum depend on the number of threads.
    linalg::set_backend_threads(1);
    establish_numerical_context({bits >= 256 ? bits : 256});
#if defined(MAHOQC_ENABLE_MPFR)
    if (bits >= 256)
        Probe<MultiPrecision, MultiPrecision>().run();
    else
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        if (bits == 113)
        Probe<Binary128, Binary128>().run();
    else
#endif
        if (bits == 24)
        Probe<Binary32, Binary64>().run();
    else if (bits == 53)
        Probe<Binary64, Binary64>().run();
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

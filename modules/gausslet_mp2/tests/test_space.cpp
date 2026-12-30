#include "gausslet_data.hpp"
#include "live_memory.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_mp2/pair_energy.hpp"
#include "mahoqc/posthf/mp2.hpp"
#include "numbers.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <type_traits>

// Probe of the virtual space and of the energy in it (G5, part A). It reads output documents of
// mahoqc-gausslet-scf and commands with exact dyadics and writes numbers of production only.
// tools/symbolic/mp2_gausslet.py owns every expected value.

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

    void read(const std::filesystem::path& path) {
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
        factors_ = std::make_unique<const Factors>(
            gausslet_product::rebuild_factors(app::read_hamiltonian<Real, Work>(
                *member(*results, "hamiltonian"), "hamiltonian", path.parent_path())));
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
        const Index n = orbitals_.rows(), occupied = reference().occupied(),
                    m = occupied + space_.size();
        const auto column = [&](Index p) -> linalg::ConstVectorView<Real> {
            return p < occupied ? reference().orbitals().column(p)
                                : space_.vectors.column(p - occupied);
        };
        Matrix unit(m, m), h(m, m), zero(m, m);
        std::vector<Real> integrals(static_cast<std::size_t>(m * m * m * m), Real(0));
        const auto at = [&](Index p, Index q, Index r, Index s) -> Real& {
            return integrals[static_cast<std::size_t>(p + m * (q + m * (r + m * s)))];
        };
        Workspace<Real> workspace(factors_->plan());
        const gausslet_product::OneBody<Real, Work> one(*factors_);
        const gausslet_product::Interaction<Real, Work> two(*factors_);
        Vector charges(n), image(n);
        for (Index q = 0; q < m; ++q) {
            unit(q, q) = Real(1);
            one.apply(column(q), image, workspace);
            for (Index p = 0; p <= q; ++p) {
                const Real x =
                    gausslet_scf::detail::dot<Real>(column(p), std::as_const(image).view());
                h(p, q) = h(q, p) = x;
            }
        }
        for (Index q = 0; q < m; ++q)
            for (Index p = 0; p <= q; ++p) {
                gausslet_scf::detail::multiply<Real>(column(p), column(q), charges);
                two.apply(charges, image, workspace);
                for (Index s = 0; s <= q; ++s)
                    for (Index r = 0; r <= (s == q ? p : s); ++r) {
                        gausslet_scf::detail::multiply<Real>(column(r), column(s), charges);
                        const Real x = gausslet_scf::detail::dot<Real>(
                            std::as_const(charges).view(), std::as_const(image).view());
                        for (const auto& [a, b] : {std::pair{p, q}, std::pair{q, p}})
                            for (const auto& [c, d] : {std::pair{r, s}, std::pair{s, r}})
                                at(a, b, c, d) = at(c, d, a, b) = x;
                    }
            }
        const scf::ScfProblem<Real> problem{unit.view(),
                                            std::as_const(h).view(),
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

    void command(const std::string& name) {
        if (name == "read") {
            read(word());
            std::cout << name << ' ' << orbitals_.rows() << ' ' << orbitals_.columns();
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
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    std::unique_ptr<const Factors> factors_;
    Matrix orbitals_, functions_;
    std::optional<Reference<Real, Work>> reference_;
    VirtualSpace<Real, Work> space_{};
    SpaceEnergy<Real> energy_{};
};
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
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

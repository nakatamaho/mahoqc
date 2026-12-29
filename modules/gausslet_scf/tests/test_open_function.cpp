#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_product/plan.hpp"
#include "open_function.hpp"
#include "request.hpp"

#include <algorithm>
#include <chrono>
#include <memory>
#include <optional>

// Probe of the complete integrals with one open function, GRH-EQ-109 (G3, part D). It reads a
// complete line, then commands with exact dyadics, and writes computed numbers only.
// tools/symbolic/relax_gausslet.py owns every expected value, every limit and every verdict.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_scf::testing;
using gausslet::probe::count;
using gausslet::probe::number;
using gausslet::probe::numbers;
using gausslet::probe::put;
using gausslet::probe::word;

template <RealScalar Real, RealScalar Wide> class Probe {
    using Plan = gausslet_product::ProductPlan<Real, Real>;
    using Axis = complete::PrimitiveAxis<Real, Wide>;
    using Density = complete::PairDensity<Real>;
    using Clock = std::chrono::steady_clock;

  public:
    explicit Probe(gausslet::Line<Real> line) : line_(std::move(line)) {}

    void run() {
        for (std::string name; std::cin >> name;) {
            try {
                command(name);
            } catch (const Error& e) {
                std::cout << " error " << to_string(e.kind()) << ' ' << e.what();
            }
            std::cout << std::endl;
        }
    }

  private:
    void lap(const char* name) {
        const Clock::time_point now = Clock::now();
        std::cout << " ms-" << name << ' '
                  << std::chrono::duration_cast<std::chrono::milliseconds>(now - last_).count()
                  << std::flush;
        last_ = now;
    }

    const Plan& plan() const {
        if (!plan_)
            throw std::runtime_error("Probe without a plan");
        return *plan_;
    }

    // Sites, distinct axes, sum and maps, in the words of the probe of part C of G2.
    void put_plan() const {
        for (const auto& axis : plan().axes())
            std::cout << ' ' << axis.sites.first << ' ' << axis.sites.last;
        for (const Index s : plan().sets())
            std::cout << ' ' << s;
        const auto put_numbers = [](const auto& x) {
            std::cout << ' ' << x.size();
            for (const Real& value : x)
                put(value);
        };
        put_numbers(plan().sum().exponents);
        put_numbers(plan().sum().weights);
        for (const auto& axis : plan().axes()) {
            put_numbers(axis.map.centers);
            put_numbers(axis.map.cores);
            put(*axis.map.strength);
            put(axis.map.spacing);
            put(axis.map.offset);
        }
    }

    // The plan with a sum that no request gives, by the internal entry of G2.
    void give_sum() {
        const Plan& p = plan();
        gausslet::GaussianSum<Real> sum{};
        sum.exponents = numbers<Real>();
        sum.weights = numbers<Real>();
        if (sum.exponents.empty() || sum.exponents.size() != sum.weights.size())
            throw std::runtime_error("Sum without a weight for each exponent");
        const gausslet_product::detail::PlanParts<Real, Real> parts{
            p.charges(), p.positions(), p.axes(), std::move(sum), p.accuracy()};
        orbitals_ = linalg::Matrix<Real>(0, 0);
        plan_.emplace(gausslet_product::detail::Planner::complete(parts));
    }

    void give() {
        const Index columns = count(1, 4), n = plan().sizes().functions;
        orbitals_ = linalg::Matrix<Real>(n, columns);
        for (Index k = 0; k < columns; ++k)
            for (Index i = 0; i < n; ++i)
                orbitals_(i, k) = number<Real>();
    }

    // For the potential of the product of two orbitals: its integrals with the product of every
    // open function and each orbital, and with every product of two orbitals. The terms of the sum
    // can be divided: `part` has the terms part, part + parts, ...
    // The answer also tells what was used, from the objects that did the work: the significands,
    // the cut of the pairs, for each distinct axis products, cut, amplitudes that are not zero,
    // outer nodes with the first and the last one, inner nodes and the count of the roundings;
    // each term when it is added, with the nodes at which it is sharp; and the pairs of each sum.
    void open() {
        const Index c = count(0, 3), d = count(0, 3);
        const Index cut = count(0, 4096), square = count(0, 100000);
        const bool even = count(0, 1) == 1;
        complete::RuleSize size{};
        size.order = count(2, 200);
        size.inner = count(2, 200);
        size.exponent = count(1, 600);
        size.switch_ = count(0, 1000);
        const Index parts = count(1, 100), part = count(0, parts - 1);
        const Index columns = orbitals_.columns();
        complete::require(orbitals_.rows() == plan().sizes().functions && c < columns &&
                              d < columns,
                          ErrorKind::invalid_input, "No orbitals of this plan");
        last_ = Clock::now();
        std::vector<std::unique_ptr<const Axis>> distinct;
        complete::Axes<Real, Wide> axes{};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& axis = plan().axes()[i];
            if (plan().sets()[i] == gausslet::detail::size(distinct.size()))
                distinct.push_back(std::make_unique<const Axis>(line_, axis.map, axis.sites.first,
                                                                axis.size(), cut));
            axes[i] = distinct[place(plan().sets()[i])].get();
        }
        complete::require(!even || (axes[0]->symmetric() && axes[1]->symmetric()),
                          ErrorKind::invalid_input, "Axes are not symmetric");
        const std::array<linalg::Matrix<Wide>, 3> amplitudes{
            axes[0]->amplitudes(cut), axes[1]->amplitudes(cut), axes[2]->amplitudes(cut)};
        const complete::PairFalls<Real, Wide> falls(axes[0]->width, square);
        std::cout << " precision " << scalar_traits<Real>::precision() << ' '
                  << scalar_traits<Wide>::precision() << " pairs " << falls.kept.size() - 1;
        // The amplitudes of one orbital of LiH take a quarter of the memory of a density. So
        // they are formed again for each use.
        const auto amplitudes_of = [&](Index k) -> complete::Orbital<Real> {
            return complete::expand<Real, Wide>(
                amplitudes,
                linalg::ConstVectorView<Real>(orbitals_.data() + k * orbitals_.rows(),
                                              orbitals_.rows(), 1),
                even);
        };
        const auto product = [&](Index a, Index b) -> Density {
            Density result = complete::empty_density(axes, even);
            const complete::Orbital<Real> f = amplitudes_of(a);
            if (a == b)
                complete::add_product<false>(f, f, falls.kept, result);
            else
                complete::add_product<false>(f, amplitudes_of(b), falls.kept, result);
            return result;
        };
        Density density = product(c, d);
        lap("density");
        Density potential = complete::empty_density(axes, even);
        std::vector<std::unique_ptr<const complete::EqualSteps<Real, Wide>>> rules;
        for (const auto& axis : distinct)
            rules.push_back(std::make_unique<const complete::EqualSteps<Real, Wide>>(*axis, size));
        std::vector<Index> inner;
        for (std::size_t s = 0; s < rules.size(); ++s) {
            const Index axis = std::find_if(axes.begin(), axes.end(),
                                            [&](const Axis* x) { return x == distinct[s].get(); }) -
                               axes.begin();
            const linalg::Matrix<Wide>& a = amplitudes[place(axis)];
            Index present = 0;
            for (Index j = 0; j < a.columns(); ++j)
                for (Index i = 0; i < a.rows(); ++i)
                    present += a(i, j) != 0 ? 1 : 0;
            const auto& nodes = rules[s]->nodes().u;
            inner.push_back(distances(*rules[s]));
            std::cout << " axis " << distinct[s]->products() << ' ' << distinct[s]->cut << ' '
                      << present << ' ' << nodes.size();
            put(nodes.front());
            put(nodes.back());
            std::cout << ' ' << inner.back() << ' ' << rules[s]->roundings();
        }
        const auto& sum = plan().sum();
        for (std::size_t q = place(part); q < sum.exponents.size(); q += place(parts)) {
            const Real &exponent = sum.exponents[q], &weight = sum.weights[q];
            std::cout << " term " << q;
            put(exponent);
            put(weight);
            for (std::size_t s = 0; s < rules.size(); ++s)
                std::cout << ' ' << sharp_nodes(*rules[s], exponent, inner[s]);
            std::vector<linalg::Matrix<Real>> plain, half;
            for (const auto& rule : rules) {
                plain.push_back(rule->factor(exponent));
                half.push_back(even ? complete::folded(plain.back()) : linalg::Matrix<Real>(0, 0));
            }
            const auto side = [&](std::size_t i) -> const linalg::Matrix<Real>& {
                const std::size_t s = place(plan().sets()[i]);
                return even && i < 2 ? half[s] : plain[s];
            };
            add_potential(density, side(0), side(1), side(2), weight, potential);
        }
        rules.clear();
        std::vector<Real>().swap(density.values); // the next products take its memory
        lap("potential");
        const std::array<linalg::Matrix<Real>, 3> sides{
            open_side<Real, Wide>(amplitudes[0], even), open_side<Real, Wide>(amplitudes[1], even),
            open_side<Real, Wide>(amplitudes[2], false)};
        for (Index b = 0; b < columns; ++b) {
            const OpenSum<Real> joined = open_sum(amplitudes_of(b), falls.kept, potential);
            const std::vector<Real> values = at_functions(sides, joined);
            std::cout << " open " << joined.pairs << ' ' << values.size();
            for (const Real& value : values)
                put(value);
        }
        lap("open");
        for (Index b = 0; b < columns; ++b)
            for (Index a = 0; a <= b; ++a) {
                std::cout << " integral";
                put(density_times<Wide>(product(a, b), potential));
            }
        lap("integrals");
    }

    void command(const std::string& name) {
        if (name == "plan") {
            const auto input = gausslet_product::testing::read_system<Real>();
            const auto request = gausslet_product::testing::read_request<Real>();
            orbitals_ = linalg::Matrix<Real>(0, 0);
            plan_.reset();
            plan_.emplace(gausslet_product::plan<Real>(system::make_molecule(input), request));
            std::cout << name;
            put_plan();
        } else if (name == "sum") {
            give_sum();
            std::cout << name;
            put_plan();
        } else if (name == "give") {
            give();
            std::cout << name;
        } else if (name == "open") {
            std::cout << name;
            open();
        } else {
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    gausslet::Line<Real> line_;
    std::optional<Plan> plan_;
    linalg::Matrix<Real> orbitals_;
    Clock::time_point last_ = Clock::now();
};
} // namespace

// As in the probe of G2: without binary128 for the small sets only.
int main() try {
    std::ios::sync_with_stdio(false);
    establish_numerical_context({256});
#if defined(MAHOQC_ENABLE_BINARY128)
    Probe<Binary64, Binary128>(gausslet::probe::read_line<Binary64>()).run();
#else
    Probe<Binary64, Binary64>(gausslet::probe::read_line<Binary64>()).run();
#endif
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

#include "complete.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_product/dense.hpp"
#include "mahoqc/gausslet_product/errors.hpp"
#include "mahoqc/system/elements.hpp"
#include "probe.hpp"
#include "solver.hpp"

#include <chrono>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <tuple>

// Probe of the error of the diagonal rule, GPB-EQ-009, by complete integrals, GPB-EQ-010. It
// reads a complete line, then commands with exact dyadics, and writes computed numbers only.
// tools/symbolic/complete_gausslet.py owns every expected value, every limit and every verdict.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_product;
using namespace mahoqc::gausslet_product::complete;
using gausslet::probe::count;
using gausslet::probe::number;
using gausslet::probe::numbers;
using gausslet::probe::put;
using gausslet::probe::word;

template <RealScalar Real, RealScalar Wide> class Probe {
    using Plan = ProductPlan<Real, Real>;
    using Factors = ProductFactors<Real, Real>;
    using Axis = PrimitiveAxis<Real, Wide>;
    using Vector = linalg::Vector<Real>;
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
    // A named number of the output.
    template <RealScalar Any> static void show(const char* name, const Any& x) {
        std::cout << ' ' << name;
        put(x);
    }
    static void show(const char* name, Index x) { std::cout << ' ' << name << ' ' << x; }

    // Milliseconds since the last call, for the record only.
    void lap(const char* name) {
        const Clock::time_point now = Clock::now();
        const Index passed(
            std::chrono::duration_cast<std::chrono::milliseconds>(now - last_).count());
        std::cout << " ms-" << name << ' ' << passed << std::flush;
        last_ = now;
    }

    void read_plan() {
        io::SystemInput<Real> input;
        Index electrons = 0;
        for (Index left = count(1, 100); left > 0; --left) {
            const int z = static_cast<int>(count(1, 118));
            electrons += z;
            io::Atom<Real> atom;
            atom.element = std::string(system::element_symbol(z));
            for (Real& x : atom.position)
                x = number<Real>();
            input.geometry.atoms.push_back(std::move(atom));
        }
        input.multiplicity = 1 + electrons % 2;
        ProductRequest<Real> r{
            number<Real>(), number<Real>(), number<Real>(), Real(1), {}, {0}, {}};
        if (word() == "margin") {
            r.box = number<Real>();
        } else {
            std::array<SiteLabels, 3> sites;
            for (SiteLabels& s : sites) {
                s.first = count();
                s.last = count();
            }
            r.box = sites;
        }
        for (OnSites& x : r.alignment)
            x = word() == "both" ? OnSites::both : OnSites::first;
        r.accuracy.bits = count();
        r.accuracy.more_sites = count();
        r.accuracy.more_nodes = count();
        r.sum.tolerance = number<Real>();
        r.sum.range = number<Real>();
        r.sum.last_node = number<Real>();
        factors_.reset();
        forget();
        plan_.emplace(gausslet_product::plan<Real>(system::make_molecule(input), r));
        std::cout << "plan";
        put_plan();
    }

    // The same plan with a sum that no request gives, by the internal entry. The numbers that
    // describe the error of a sum are zero, because it stands for itself.
    void give_sum() {
        const Plan& p = plan();
        gausslet::GaussianSum<Real> sum{};
        sum.exponents = numbers<Real>();
        sum.weights = numbers<Real>();
        if (sum.exponents.empty() || sum.exponents.size() != sum.weights.size())
            throw std::runtime_error("Sum without a weight for each exponent");
        const gausslet_product::detail::PlanParts<Real, Real> parts{
            p.charges(), p.positions(), p.axes(), std::move(sum), p.accuracy()};
        factors_.reset();
        forget();
        plan_.emplace(gausslet_product::detail::Planner::complete(parts));
        std::cout << "sum";
        put_plan();
    }

    void put_plan() const {
        for (const auto& axis : plan_->axes())
            std::cout << ' ' << axis.sites.first << ' ' << axis.sites.last;
        for (const Index s : plan_->sets())
            std::cout << ' ' << s;
        for (const auto* x : {&plan_->sum().exponents, &plan_->sum().weights}) {
            std::cout << ' ' << x->size();
            for (const Real& value : *x)
                put(value);
        }
        for (const auto& axis : plan_->axes()) { // the maps, for the checker
            const auto& map = axis.map;
            for (const auto* x : {&map.centers, &map.cores}) {
                std::cout << ' ' << x->size();
                for (const Real& value : *x)
                    put(value);
            }
            put(*map.strength);
            put(map.spacing);
            put(map.offset);
        }
    }

    const Plan& plan() const {
        require(plan_.has_value(), ErrorKind::invalid_input, "Probe without a plan");
        return *plan_;
    }
    const Factors& factors() const {
        require(factors_ != nullptr, ErrorKind::invalid_input, "Probe without factors");
        return *factors_;
    }

    static RuleSize read_size() {
        RuleSize s{};
        s.order = count(2, 200);
        s.inner = count(2, 200);
        s.exponent = count(1, 600);
        s.switch_ = count(0, 1000);
        return s;
    }

    // The primitives of the distinct axes.
    std::vector<std::shared_ptr<const Axis>> primitives(Index cut) {
        if (const auto old = kept_axes_.find(cut); old != kept_axes_.end())
            return old->second;
        std::vector<std::shared_ptr<const Axis>> result;
        for (std::size_t i = 0; i < 3; ++i)
            if (plan().sets()[i] == gausslet::detail::size(result.size())) {
                const auto& axis = plan().axes()[i];
                result.push_back(std::make_shared<const Axis>(line_, axis.map, axis.sites.first,
                                                              axis.size(), cut));
            }
        if (keep_)
            kept_axes_.emplace(cut, result);
        return result;
    }
    Axes<Real, Wide> axes(const std::vector<std::shared_ptr<const Axis>>& distinct) const {
        Axes<Real, Wide> result;
        for (std::size_t i = 0; i < 3; ++i)
            result[i] = distinct[place(plan().sets()[i])].get();
        return result;
    }

    // Rule (a) or (b) on one axis.
    using Shared = std::shared_ptr<const linalg::Matrix<Real>>;
    struct Rule {
        std::function<Shared(const Real&)> factor;
        std::function<const MapNodes<Wide>&()> nodes;
        std::function<std::vector<InnerNode<Wide>>(const Real&, Index)> inner_nodes;
        Index roundings;
    };
    Rule make_rule(const std::string& name, const Axis& axis, const RuleSize& size) {
        const std::tuple key{&axis, name, size.order, size.inner, size.exponent, size.switch_};
        if (const auto old = kept_rules_.find(key); old != kept_rules_.end())
            return old->second;
        const auto wrap = [this](auto rule) -> Rule {
            const auto kept = std::make_shared<std::map<Real, Shared>>();
            const auto factor = [rule, kept, keep = keep_](const Real& x) -> Shared {
                if (const auto old = kept->find(x); old != kept->end())
                    return old->second;
                auto result = std::make_shared<const linalg::Matrix<Real>>(rule->factor(x));
                if (keep)
                    kept->emplace(x, result);
                return result;
            };
            return {factor, [rule]() -> const MapNodes<Wide>& { return rule->nodes(); },
                    [rule](const Real& x, Index skip) -> std::vector<InnerNode<Wide>> {
                        return rule->inner_nodes(x, skip);
                    },
                    rule->roundings()};
        };
        std::optional<Rule> result;
        if (name == "steps")
            result = wrap(std::make_shared<const EqualSteps<Real, Wide>>(axis, size));
        else if (name == "panels")
            result = wrap(std::make_shared<const Panels<Real, Wide>>(axis, size));
        else
            throw std::runtime_error("Unknown rule " + name);
        if (keep_)
            kept_rules_.emplace(key, *result);
        return *result;
    }

    // From now on keep axes, rules and factors for the next commands. Small sets only: the
    // factors of a complete run would take several GiB.
    void keep() {
        keep_ = true;
        std::cout << "keep";
    }
    // Nothing of another plan stays.
    void forget() {
        kept_rules_.clear();
        kept_axes_.clear();
        orbitals_ = linalg::Matrix<Real>(0, 0);
    }
    void need_orbitals() const {
        require(orbitals_.rows() == plan().sizes().functions && orbitals_.columns() > 0,
                ErrorKind::invalid_input, "No orbitals of this plan");
    }

    // Nodes of a rule: reference coordinate, position and density; and a sample of the inner
    // nodes for some exponents.
    void put_nodes() {
        const auto axis = place(count(0, 2));
        const Index cut = count(0, 4096);
        const std::string name = word();
        const RuleSize size = read_size();
        const std::vector<Real> exponents = numbers<Real>();
        const Index skip = count(1, 1 << 30);
        const auto distinct = primitives(cut);
        std::cout << "nodes";
        const Rule rule = make_rule(name, *axes(distinct)[axis], size);
        const MapNodes<Wide>& nodes = rule.nodes();
        std::cout << ' ' << nodes.u.size();
        for (std::size_t p = 0; p < nodes.u.size(); ++p)
            for (const Wide& x : {nodes.u[p], nodes.x[p], nodes.density[p]})
                put(x);
        for (const Real& exponent : exponents) {
            const std::vector<InnerNode<Wide>> inner = rule.inner_nodes(exponent, skip);
            std::cout << ' ' << inner.size();
            for (const auto& node : inner)
                for (const Wide& x : {node.outer, node.scaled, node.x, node.u, node.density})
                    put(x);
        }
    }

    // Elements of factors: for each exponent the largest one with its place, the diagonal, and
    // those at given places.
    void put_elements() {
        const auto axis = place(count(0, 2));
        const Index cut = count(0, 4096);
        const std::string name = word();
        const RuleSize size = read_size();
        const std::vector<Real> exponents = numbers<Real>();
        std::vector<std::array<Index, 2>> places(place(count(0, 10000)));
        for (auto& x : places)
            x = {count(), count()};
        const auto distinct = primitives(cut);
        std::cout << "elements";
        const Rule rule = make_rule(name, *axes(distinct)[axis], size);
        for (const Real& exponent : exponents) {
            const Shared factor = rule.factor(exponent);
            const linalg::Matrix<Real>& p = *factor;
            Index row = 0, column = 0;
            for (Index j = 0; j < p.columns(); ++j)
                for (Index i = 0; i <= j; ++i)
                    if (p(i, j) > p(row, column)) {
                        row = i;
                        column = j;
                    }
            std::cout << ' ' << p.rows() << ' ' << row << ' ' << column;
            put(p(row, column));
            for (Index i = 0; i < p.rows(); ++i)
                put(p(i, i));
            for (const auto& [i, j] : places) {
                require(i >= 0 && j >= 0 && i < p.rows() && j < p.columns(),
                        ErrorKind::invalid_input, "Place outside the factor");
                put(p(i, j));
            }
        }
    }

    // Integrals of the pairs of functions of one axis for every term. The caller multiplies
    // the axes, so no array of three dimensions is formed.
    void put_integrals() {
        const auto axis = place(count(0, 2));
        const Index cut = count(0, 4096);
        const std::string name = word();
        const RuleSize size = read_size();
        const auto distinct = primitives(cut);
        std::cout << "integrals";
        for (const auto& matrix : integrals_of(*axes(distinct)[axis], name, size))
            for (Index j = 0; j < matrix.columns(); ++j)
                for (Index i = 0; i < matrix.rows(); ++i)
                    put(matrix(i, j));
    }

    // For each term the integrals of the pairs (i, j), i <= j, of one axis.
    std::vector<linalg::Matrix<Real>> integrals_of(const Axis& axis, const std::string& name,
                                                   const RuleSize& size) {
        using linalg::Transpose;
        const linalg::Matrix<Real> d = pair_densities(axis);
        const Rule rule = make_rule(name, axis, size);
        std::vector<linalg::Matrix<Real>> terms;
        for (const Real& exponent : plan().sum().exponents) {
            const Shared factor = rule.factor(exponent);
            const linalg::Matrix<Real>& p = *factor;
            linalg::Matrix<Real> half(d.rows(), d.columns());
            linalg::multiply(Transpose::none, Transpose::none, Real(1), p.view(), d.view(), Real(0),
                             half.view());
            auto& one = terms.emplace_back(d.columns(), d.columns());
            linalg::multiply(Transpose::transpose, Transpose::none, Real(1), d.view(),
                             std::as_const(half).view(), Real(0), one.view());
        }
        return terms;
    }

    // Item 3: the lowest singlet of two electrons in the complete space of pairs, with the
    // diagonal rule and with the complete integrals. A state is a symmetric matrix of
    // coefficients; the complete interaction acts on it axis by axis.
    void two_electrons() {
        const Index cut = count(0, 4096);
        const std::string name = word();
        const RuleSize size = read_size();
        need_orbitals();
        std::vector<std::vector<linalg::Matrix<Real>>> integrals; // of the distinct axes
        for (const auto& axis : primitives(cut))
            integrals.push_back(integrals_of(*axis, name, size));
        const auto& sum = plan().sum();
        const Index n = plan().sizes().functions;
        const std::array<Index, 3> shape{plan().axes()[0].size(), plan().axes()[1].size(),
                                         plan().axes()[2].size()};
        const Index limit = Index(1) << 30;
        const linalg::Matrix<Real> h = one_body_matrix(factors(), limit);
        const linalg::Matrix<Real> v = interaction_matrix(factors(), limit);
        const auto complete_action = [&](const std::vector<Real>& in,
                                         std::vector<Real>& out) -> void {
            // in(j, l) -> out(i, k) = sum over j, l of (i j|k l) in(j, l).
            for (std::size_t q = 0; q < sum.exponents.size(); ++q) {
                std::vector<Real> x = in, y(in.size());
                Index stride = 1;
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const Index m = shape[axis];
                    const auto& b = integrals[place(plan().sets()[axis])][q];
                    const auto pair = [](Index i, Index j) -> Index {
                        return std::min(i, j) + std::max(i, j) * (std::max(i, j) + 1) / 2;
                    };
                    std::fill(y.begin(), y.end(), Real(0));
                    for (Index s = 0; s < n; ++s) {
                        const Index i = s / stride % m;
                        for (Index r = 0; r < n; ++r) {
                            const Index k = r / stride % m;
                            Real value(0);
                            for (Index l = 0; l < m; ++l)
                                for (Index j = 0; j < m; ++j)
                                    value +=
                                        b(pair(i, j), pair(k, l)) *
                                        x[place(s + (j - i) * stride + n * (r + (l - k) * stride))];
                            y[place(s + n * r)] = value;
                        }
                    }
                    std::swap(x, y);
                    stride *= m;
                }
                for (std::size_t s = 0; s < out.size(); ++s)
                    out[s] += sum.weights[q] * x[s];
            }
        };
        std::cout << "two";
        for (const bool complete : {false, true}) {
            const auto action = [&](const std::vector<Real>& in, std::vector<Real>& out) {
                std::fill(out.begin(), out.end(), Real(0));
                for (Index k = 0; k < n; ++k)
                    for (Index i = 0; i < n; ++i) {
                        Real value(0);
                        for (Index j = 0; j < n; ++j)
                            value +=
                                h(j, i) * in[place(j + n * k)] + in[place(i + n * j)] * h(j, k);
                        out[place(i + n * k)] = value;
                    }
                if (complete)
                    complete_action(in, out);
                else
                    for (Index k = 0; k < n; ++k)
                        for (Index i = 0; i < n; ++i)
                            out[place(i + n * k)] += v(i, k) * in[place(i + n * k)];
            };
            // Lanczos steps with complete orthogonalization, from a symmetric state.
            const Index steps = 120, length = n * n;
            std::vector<std::vector<Real>> basis;
            std::vector<Real> state(place(length)), image(place(length));
            for (Index k = 0; k < n; ++k)
                for (Index i = 0; i < n; ++i)
                    state[place(i + n * k)] = orbitals_(i, 0) * orbitals_(k, 0);
            linalg::Matrix<Real> small(steps, steps);
            Real energy(0), residual(0), beta(0);
            Index used = 0;
            for (Index step = 0; step < steps; ++step) {
                for (int pass = 0; pass < 2; ++pass)
                    for (const auto& b : basis) {
                        const Real part = sum_of_products(b, state);
                        for (std::size_t s = 0; s < b.size(); ++s)
                            state[s] -= part * b[s];
                    }
                const Real norm = math::sqrt(sum_of_products(state, state));
                for (Real& s : state)
                    s /= norm;
                basis.push_back(state);
                action(state, image);
                small(step, step) = sum_of_products(state, image);
                if (step > 0)
                    small(step, step - 1) = small(step - 1, step) = beta;
                std::vector<Real> rest = image;
                for (const auto& b : basis) {
                    const Real part = sum_of_products(b, rest);
                    for (std::size_t s = 0; s < b.size(); ++s)
                        rest[s] -= part * b[s];
                }
                beta = math::sqrt(sum_of_products(rest, rest));
                used = step + 1;
                linalg::Matrix<Real> turn(used, used);
                linalg::Vector<Real> values(used);
                for (Index j = 0; j < used; ++j)
                    for (Index i = 0; i < used; ++i)
                        turn(i, j) = small(i, j);
                linalg::symmetric_eigen(turn.view(), values.view());
                energy = values(0);
                residual = beta * math::abs(turn(used - 1, 0));
                if (residual < Real(1) / 100000000)
                    break;
                state = rest;
            }
            show(complete ? "complete" : "diagonal", energy);
            show("residual", residual);
            show("steps", used);
        }
    }
    static Real sum_of_products(const std::vector<Real>& a, const std::vector<Real>& b) {
        Real sum(0);
        for (std::size_t i = 0; i < a.size(); ++i)
            sum += a[i] * b[i];
        return sum;
    }

    // GPB-EQ-110 on one axis for all pairs i <= j of its functions.
    static linalg::Matrix<Real> pair_densities(const Axis& axis) {
        const Index n = axis.sites, m = axis.count;
        const Wide rate = 1 / Wide(4 * axis.width * axis.width);
        std::vector<Wide> falls;
        for (Index d = 0; d < m; ++d)
            falls.push_back(math::exp(Wide(-rate * math::from_integer<Wide>(d * d))));
        const linalg::Matrix<Wide> f = axis.amplitudes(axis.cut);
        linalg::Matrix<Real> result(axis.products(), n * (n + 1) / 2);
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i <= j; ++i)
                for (Index a = 0; a < axis.products(); ++a) {
                    Wide sum(0);
                    for (Index k = std::max(Index(0), a - m + 1); k <= std::min(a, m - 1); ++k)
                        sum += f(k, i) * f(a - k, j) * falls[place(magnitude(2 * k - a))];
                    result(a, i + j * (j + 1) / 2) = math::convert<Real>(sum);
                }
        return result;
    }

    // The product a b of two orbitals, or the sum of the squares of all of them, with the cuts
    // |m| <= cut of the amplitudes and |m - m'|^2 <= square of the pairs.
    struct Charges {
        Index a = -1, b = -1; // a < 0: the sum
        Index cut = 0, square = 0;
        bool total() const { return a < 0; }
        // The orbitals that are needed.
        std::vector<Index> orbitals(Index all) const {
            std::vector<Index> result;
            for (Index k = 0; total() && k < all; ++k)
                result.push_back(k);
            if (!total())
                result.push_back(a);
            if (!total() && b != a)
                result.push_back(b);
            return result;
        }
    };
    Charges read_charges() const {
        Charges x;
        if (const std::string kind = word(); kind == "product") {
            x.a = count(0, orbitals_.columns() - 1);
            x.b = count(0, orbitals_.columns() - 1);
        } else if (kind != "sum") {
            throw std::runtime_error("Unknown density " + kind);
        }
        return x;
    }
    // One density, which then stands on both sides, or two.
    std::vector<Charges> read_densities(bool with_cuts) const {
        std::vector<Charges> result;
        for (Index left = count(1, 2); left > 0; --left) {
            result.push_back(read_charges());
            if (with_cuts) {
                result.back().cut = count(0, 4096);
                result.back().square = count(0, 100000);
            }
        }
        return result;
    }

    static linalg::ConstVectorView<Real> column(const linalg::Matrix<Real>& c, Index k) {
        return linalg::ConstVectorView<Real>(c.data() + k * c.rows(), c.rows(), 1);
    }

    // One evaluation of a complete integral of the first and the last density. Each term is
    // printed under the name `label` without its weight, so that the reader can form the sum.
    Wide evaluate(const char* label, const std::string& name, const RuleSize& size,
                  const Axes<Real, Wide>& axis, const std::vector<PairDensity<Real>>& d,
                  Index& roundings) {
        const auto& sum = plan().sum();
        const bool even = d.front().even;
        const bool same_y = axis[1] == axis[0], same_z = axis[2] == axis[0];
        const Rule x = make_rule(name, *axis[0], size);
        const Rule y = same_y ? x : make_rule(name, *axis[1], size);
        const Rule z = same_z ? x : make_rule(name, *axis[2], size);
        roundings = x.roundings + y.roundings + z.roundings + 3;
        Clock::duration spent{};
        const auto factor = [&](const Rule& rule, const Real& exponent) -> Shared {
            const Clock::time_point start = Clock::now();
            const Shared p = rule.factor(exponent);
            spent += Clock::now() - start;
            return p;
        };
        Wide total(0);
        for (std::size_t q = 0; q < sum.exponents.size(); ++q) {
            const Real& exponent = sum.exponents[q];
            const Shared px = factor(x, exponent);
            const Shared py = same_y ? px : factor(y, exponent);
            const Shared pz = same_z ? px : factor(z, exponent);
            linalg::Matrix<Real> half_x, half_y;
            if (even) {
                half_x = folded(*px);
                if (!same_y)
                    half_y = folded(*py);
            }
            const linalg::Matrix<Real>& left = even ? half_x : *px;
            const linalg::Matrix<Real>& middle = !even ? *py : same_y ? half_x : half_y;
            const Wide term = contract<Real, Wide>(d.front(), d.back(), left, middle, *pz);
            show(label, term);
            total += math::convert<Wide>(sum.weights[q]) * term;
        }
        show("ms-factors",
             Index(std::chrono::duration_cast<std::chrono::milliseconds>(spent).count()));
        return total;
    }

    void solve() {
        const Index roots = count(1, 4);
        std::array<bool, 3> even;
        for (bool& x : even)
            x = count(0, 1) == 1;
        const Real tolerance = number<Real>();
        last_ = Clock::now();
        std::cout << "solve";
        factors_ = std::make_unique<const Factors>(prepare_one_body(plan(), line_));
        const Index n = plan().sizes().functions;
        orbitals_ = linalg::Matrix<Real>(n, roots);
        for (Index k = 0; k < roots; ++k) {
            testing::Root<Real> root = testing::lowest(factors(), k == 0 ? "sites" : "smooth",
                                                       tolerance, orbitals_, k, even);
            show("energy", root.energy);
            // Orthonormal and even in every bit, once and for all: production and the
            // reference use these numbers.
            if (k > 0)
                testing::orthogonalize(orbitals_, k, root.c);
            testing::mirror(plan(), even, root.c);
            const Real norm = math::sqrt(testing::dot(root.c, root.c));
            for (Index i = 0; i < n; ++i)
                orbitals_(i, k) = root.c(i) / norm;
        }
        show("digest", digest());
        lap("orbitals");
    }

    // A number that changes with any bit of the orbitals, so that several processes can show
    // that they used the same ones.
    Index digest() const {
        std::uint64_t value = 14695981039346656037U;
        for (Index k = 0; k < orbitals_.columns(); ++k)
            for (Index i = 0; i < orbitals_.rows(); ++i)
                for (const char c : gausslet::text(gausslet::exact_dyadic(orbitals_(i, k))) + ' ')
                    value = (value ^ static_cast<unsigned char>(c)) * 1099511628211U;
        return static_cast<Index>(value >> 2U);
    }

    // The pair factors for the diagonal rule.
    void pairs() {
        std::cout << "pairs";
        last_ = Clock::now();
        factors_ = std::make_unique<const Factors>(add_interaction(factors()));
        lap("pairs");
    }

    // The one-body factors alone.
    void prepare() {
        factors_ = std::make_unique<const Factors>(prepare_one_body(plan(), line_));
        std::cout << "prepare";
    }

    // Given weights and pair factors, without errors, for each distinct axis.
    void inject() {
        std::vector<AxisFactors<Real, Real>> sets;
        std::vector<gausslet::PairFactors<Real, Real>> pairs;
        for (std::size_t i = 0; i < 3; ++i) {
            if (plan().sets()[i] != gausslet::detail::size(sets.size()))
                continue;
            sets.push_back(factors().axis(i));
            sets.back().weights = numbers<Real>();
            sets.back().weight_record = {};
            pairs.push_back({plan().axes()[i].size(), plan().terms(), numbers<Real>(),
                             std::vector<gausslet::PairRecord<Real>>(place(plan().terms()))});
        }
        factors_ = std::make_unique<const Factors>(plan(), line_, sets, pairs);
        std::cout << "inject";
    }

    // Orbitals given by the caller, in place of `solve`.
    void give() {
        const Index roots = count(1, 4), n = plan().sizes().functions;
        orbitals_ = linalg::Matrix<Real>(n, roots);
        for (Index k = 0; k < roots; ++k)
            for (Index i = 0; i < n; ++i)
                orbitals_(i, k) = number<Real>();
        std::cout << "give";
    }

    // Charges of the diagonal rule with every product exact or normal, or a refusal: a loss
    // below the normal range would be in no estimate.
    Vector charges(const Charges& which) const {
        const Index n = orbitals_.rows();
        Vector q(n);
        const auto product = [&](Index i, Index a, Index b) -> Real {
            const Real &x = orbitals_(i, a), &y = orbitals_(i, b);
            const Real value = x * y;
            require(x == 0 || y == 0 || math::abs(value) > scalar_traits<Real>::smallest_normal(),
                    ErrorKind::numerical_failure, "Charge below the normal range");
            return value;
        };
        for (Index i = 0; i < n; ++i) {
            if (!which.total())
                q(i) = product(i, which.a, which.b);
            else
                for (Index k = 0; k < orbitals_.columns(); ++k)
                    q(i) += product(i, k, k);
        }
        return q;
    }

    static Wide inner(const Vector& a, const Vector& b) {
        Wide sum(0);
        for (Index i = 0; i < a.size(); ++i)
            sum += math::convert<Wide>(a(i)) * math::convert<Wide>(b(i));
        return sum;
    }

    // The value by the diagonal rule and the parts of its uncertainty, GPB-EQ-107 and
    // GPB-EQ-111 for the complete scalar form.
    void diagonal(const std::vector<Charges>& which) {
        const Index n = orbitals_.rows();
        const Vector q = charges(which.front()), other = charges(which.back());
        Vector image(n), size(n), other_size(n);
        Workspace<Real> workspace(plan());
        Interaction<Real, Real>(factors()).apply(other, image, workspace);
        show("diagonal", inner(q, image));
        if (n == 1) { // for an inner product by the reader
            show("one-charge", q(0));
            show("one-image", image(0));
        }
        const auto errors =
            interaction_errors(factors(), std::as_const(q).view(), std::as_const(other).view());
        // The bound increases with the absolute charges. Those of the exact products are
        // larger than the stored ones by a factor below 1 + 4 epsilon.
        const Wide more = 1 + 16 * math::convert<Wide>(scalar_traits<Real>::epsilon());
        show("weights", Wide(math::convert<Wide>(errors.weights) * more));
        show("interaction", Wide(math::convert<Wide>(errors.interaction) * more));

        // Each leg carries the roundings of its charge.
        Index roundings = interaction_roundings(plan());
        for (const Charges& leg : {which.front(), which.back()})
            roundings += leg.total() ? orbitals_.columns() : 1;
        const Wide inflation = math::convert<Wide>(rounding_inflation<Real, Real>(roundings));
        const Factors positive = factors().absolute();
        Wide leg(0);
        for (Index i = 0; i < n; ++i) {
            size(i) = math::abs(q(i));
            other_size(i) = math::abs(other(i));
            leg += math::convert<Wide>(size(i));
        }
        gausslet_product::detail::apply_interaction<Real, Real>(positive, other_size.view(),
                                                                image.view(), workspace);
        const Wide lost = allowance(positive, other_size) * leg * more;
        const Wide whole_size = inner(size, image) * more + lost;
        // The last inner product in Wide has n products and n additions.
        const Wide reduction =
            math::from_integer<Wide>(4 * n + 4) * scalar_traits<Wide>::epsilon() * whole_size;
        show("action", Wide(Wide(inflation * whole_size + lost + reduction) * more));
        show("roundings", roundings);
        if (n == 1)
            return;
        // Wrong rules for the test of the gate: on the x axis the weights of the next site, or
        // of the neighbor farther from the first nucleus.
        const auto& w = factors().axis(0).weights;
        const auto& x = factors().axis(0).sites;
        const Index nx = gausslet::detail::size(w.size());
        const Real center = plan().positions()[0][0];
        for (const bool outward : {false, true}) {
            std::array<Vector, 2> wrong{Vector(n), Vector(n)};
            Wide whole(0);
            for (Index i = 0; i < n; ++i) {
                const Index k = i % nx, up = k + 1 < nx ? k + 1 : k - 1;
                const Index neighbor =
                    outward && x[place(k)].value < center ? std::max(k - 1, Index(0)) : up;
                const Real ratio = w[place(k)] / w[place(neighbor)];
                wrong[0](i) = q(i) * ratio;
                wrong[1](i) = other(i) * ratio;
                whole += math::convert<Wide>(wrong[0](i));
            }
            Interaction<Real, Real>(factors()).apply(wrong[1], image, workspace);
            show(outward ? "outward" : "next", inner(wrong[0], image));
            show(outward ? "outward-charge" : "next-charge", whole);
        }
    }

    void put_rule() {
        const std::vector<Charges> which = read_densities(false);
        need_orbitals();
        std::cout << "rule";
        diagonal(which);
    }

    // The allowance for underflow of docs/design/gausslet-product.md#rounding.
    Wide allowance(const Factors& positive, const Vector& size) const {
        Wide largest(1), weight(0), least(1);
        const auto larger = [&largest](const Wide& x) { largest *= math::max(x, Wide(1)); };
        for (const Real& x : plan().sum().weights)
            weight = math::max(weight, math::convert<Wide>(x));
        larger(weight);
        Wide most(0);
        for (Index i = 0; i < size.size(); ++i)
            most = math::max(most, math::convert<Wide>(size(i)));
        larger(most);
        Index sites = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& w = positive.axis(i).weights;
            least *= math::convert<Wide>(*std::min_element(w.begin(), w.end()));
            sites += plan().axes()[i].size();
            Wide row(0);
            for (Index q = 0; q < plan().terms(); ++q)
                row = math::max(row,
                                gausslet_product::detail::largest_row<Wide>(positive.pair(i, q)));
            larger(row);
        }
        larger(Wide(1 / least));
        larger(Wide(1 / least));
        return math::from_integer<Wide>(8 * plan().terms() * sites) *
               math::convert<Wide>(scalar_traits<Real>::smallest_normal()) * largest;
    }

    std::vector<std::pair<std::string, RuleSize>> read_rules() const {
        std::vector<std::pair<std::string, RuleSize>> result;
        for (Index left = count(0, 9); left > 0; --left) {
            const std::string name = word();
            result.emplace_back(name, read_size());
        }
        return result;
    }

    // One integral by the complete kernel: all runs of the quadrature, those with the absolute
    // amplitudes and the cuts; with the diagonal rule if the factors have an interaction.
    void share() {
        const std::vector<Charges> which = read_densities(true);
        const bool even = count(0, 1) == 1;
        const auto runs = read_rules(), absolute_runs = read_rules();
        need_orbitals();
        std::cout << "share";
        last_ = Clock::now();
        if (factors().has_interaction()) {
            diagonal(which);
            lap("diagonal");
        }
        const auto distinct = primitives(std::max(which.front().cut, which.back().cut));
        const Axes<Real, Wide> axis = axes(distinct);
        require(!even || (axis[0]->symmetric() && axis[1]->symmetric()), ErrorKind::invalid_input,
                "Axes are not symmetric");
        const Wide volume = axis[0]->area() * axis[1]->area() * axis[2]->area();
        show("volume", volume);
        put_sum();
        std::vector<PairFalls<Real, Wide>> falls;
        std::vector<std::vector<Orbital<Real>>> orbitals;
        Index pairs = 0;
        for (const Charges& x : which) {
            cuts(x, axis);
            falls.emplace_back(axis[0]->width, x.square);
            show("omitted-pairs", falls.back().omitted);
            const std::array<linalg::Matrix<Wide>, 3> amplitudes{
                axis[0]->amplitudes(x.cut), axis[1]->amplitudes(x.cut), axis[2]->amplitudes(x.cut)};
            auto& f = orbitals.emplace_back();
            for (const Index k : x.orbitals(orbitals_.columns())) {
                f.push_back(expand<Real, Wide>(amplitudes, column(orbitals_, k), even));
                show("square", complete::square<Wide>(f.back(), even));
            }
            pairs += (which.size() == 1 ? 2 : 1) *
                     density_roundings(x.square, gausslet::detail::size(f.size()));
        }
        lap("amplitudes");
        const auto fill = [&](auto sizes) -> std::vector<PairDensity<Real>> {
            std::vector<PairDensity<Real>> result;
            for (std::size_t s = 0; s < which.size(); ++s) {
                const auto& f = orbitals[s];
                PairDensity<Real>& d = result.emplace_back(empty_density(axis, even));
                if (which[s].total() || f.size() == 1)
                    for (const auto& x : f)
                        add_product<decltype(sizes)::value>(x, x, falls[s].kept, d);
                else
                    add_product<decltype(sizes)::value>(f[0], f[1], falls[s].kept, d);
            }
            return result;
        };
        Index rule = 0;
        if (!absolute_runs.empty()) {
            const auto d = fill(std::true_type{});
            for (const auto& x : d)
                show("size-charge", charge<Wide>(x, volume));
            lap("sizes");
            for (const auto& [name, size] : absolute_runs) {
                show("size", evaluate("size-term", name, size, axis, d, rule));
                lap("size-run");
            }
        }
        if (runs.empty())
            return;
        const auto d = fill(std::false_type{});
        orbitals.clear();
        for (const auto& x : d)
            show("charge", charge<Wide>(x, volume));
        lap("density");
        for (const auto& [name, size] : runs) {
            show("complete", evaluate("term", name, size, axis, d, rule));
            show("path", rule + contraction_roundings(d.front()) + pairs);
            lap("run");
        }
    }

    // The integral of one density with single Gaussians from its values at equal steps in u.
    void sampled() {
        const std::vector<Charges> which = read_densities(true);
        const bool even = count(0, 1) == 1;
        const Index steps = count(1, 100), margin = count(0, 100);
        const std::vector<Real> exponents = numbers<Real>();
        need_orbitals();
        std::cout << "sampled";
        last_ = Clock::now();
        const Charges& x = which.front();
        const auto distinct = primitives(x.cut);
        const Axes<Real, Wide> axis = axes(distinct);
        require(which.size() == 1 && (!even || (axis[0]->symmetric() && axis[1]->symmetric())),
                ErrorKind::invalid_input, "Not one density, or axes are not symmetric");
        const std::array<Samples<Real, Wide>, 3> sides{
            Samples<Real, Wide>(*axis[0], steps, margin, even),
            Samples<Real, Wide>(*axis[1], steps, margin, even),
            Samples<Real, Wide>(*axis[2], steps, margin, false)};
        std::vector<std::array<Index, 2>> products{{x.a, x.b}};
        if (x.total()) {
            products.clear();
            for (Index k = 0; k < orbitals_.columns(); ++k)
                products.push_back({k, k});
        }
        const SampledDensity<Real, Wide> density(sides, orbitals_, products);
        const auto moments = density.moments();
        show("sampled-charge", moments[0]);
        show("sampled-absolute", moments[1]);
        show("sampled-square", moments[2]);
        for (const Real& exponent : exponents)
            show("sampled-term", density.form(exponent));
        lap("sampled");
    }

    // Differences of positions 1 and 1 + 2^-k as both rules form them.
    void split() {
        Split<Real> x;
        x.push_back(Wide(1));
        const Index k = count(1, 100);
        Wide small(1);
        for (Index i = 0; i < k; ++i)
            small /= 2;
        x.push_back(Wide(1 + small));
        std::cout << "split";
        put(x.high[1]);
        put(x.difference(1, 0));
        put(x.difference(0, 1));
    }

    // What GPB-EQ-113 needs of the sum and the metric.
    void put_sum() const {
        const auto& sum = plan().sum();
        Wide zero(0);
        for (const Real& w : sum.weights)
            zero += math::convert<Wide>(w);
        show("kernel-zero", zero);
        show("alias", sum.alias);
        show("stored-sum", sum.rounding);
        const auto errors = one_body_errors(factors());
        show("metric", errors.metric);
        show("kinetic-error", errors.kinetic);
    }

    // The norms of GPB-EQ-113 for the orbitals of one density.
    void cuts(const Charges& which, const Axes<Real, Wide>& axis) {
        const std::array<CutOverlaps<Wide>, 3> s{cut_overlaps(*axis[0], which.cut),
                                                 cut_overlaps(*axis[1], which.cut),
                                                 cut_overlaps(*axis[2], which.cut)};
        Workspace<Real> workspace(plan());
        for (const Index k : which.orbitals(orbitals_.columns())) {
            std::vector<Wide> wide;
            Wide square(0);
            for (Index i = 0; i < orbitals_.rows(); ++i) {
                wide.push_back(math::convert<Wide>(orbitals_(i, k)));
                square += wide.back() * wide.back();
            }
            show("lost-norm", cut_norm(s, wide));
            show("vector", square);
            show("kinetic", kinetic(wide));
            Vector c(orbitals_.rows()), image(orbitals_.rows());
            for (Index i = 0; i < c.size(); ++i)
                c(i) = orbitals_(i, k);
            OneBody<Real, Real>(factors()).kinetic(c, image, workspace);
            show("kinetic-action", inner(c, image));
        }
    }

    // The quadratic form of the stored kinetic matrices, in Wide: an action in Real would have
    // roundings that the bound of a gradient does not contain.
    Wide kinetic(const std::vector<Wide>& c) const {
        Wide sum(0);
        Index stride = 1;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto t = factors().kinetic(axis);
            const Index m = t.rows();
            for (Index i = 0; i < gausslet::detail::size(c.size()); ++i) {
                const Index own = i / stride % m;
                Wide row(0);
                for (Index j = 0; j < m; ++j)
                    row += math::convert<Wide>(t(j, own)) * c[place(i + (j - own) * stride)];
                sum += c[place(i)] * row;
            }
            stride *= m;
        }
        return sum;
    }

    void command(const std::string& name) {
        if (name == "plan")
            read_plan();
        else if (name == "sum")
            give_sum();
        else if (name == "nodes")
            put_nodes();
        else if (name == "elements")
            put_elements();
        else if (name == "integrals")
            put_integrals();
        else if (name == "solve")
            solve();
        else if (name == "keep")
            keep();
        else if (name == "pairs")
            pairs();
        else if (name == "prepare")
            prepare();
        else if (name == "inject")
            inject();
        else if (name == "give")
            give();
        else if (name == "two")
            two_electrons();
        else if (name == "rule")
            put_rule();
        else if (name == "share")
            share();
        else if (name == "sampled")
            sampled();
        else if (name == "split")
            split();
        else
            throw std::runtime_error("Unknown probe command " + name);
    }

    gausslet::Line<Real> line_;
    std::optional<Plan> plan_;
    std::unique_ptr<const Factors> factors_;
    linalg::Matrix<Real> orbitals_;
    Clock::time_point last_ = Clock::now();
    bool keep_ = false;
    std::map<Index, std::vector<std::shared_ptr<const Axis>>> kept_axes_; // by the cut
    std::map<std::tuple<const Axis*, std::string, Index, Index, Index, Index>, Rule> kept_rules_;
};
} // namespace

// Without binary128 the positions and the last sums are in binary64: enough for the small set
// with a short sum, not for the measurements.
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

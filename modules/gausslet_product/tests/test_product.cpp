#include "allocations.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_product/dense.hpp"
#include "mahoqc/gausslet_product/errors.hpp"
#include "mahoqc/gausslet_product/operators.hpp"
#include "mahoqc/system/elements.hpp"
#include "probe.hpp"

#include <chrono>
#include <optional>
#include <type_traits>

// Probe of the product basis, its one-body operator and its interaction. It reads a complete line,
// then commands with exact dyadics, and writes numbers of production only.
// tools/symbolic/product_gausslet.py and interact_gausslet.py own every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_product;
using gausslet::Quadrature;
using gausslet::Stored;
using gausslet::probe::count;
using gausslet::probe::number;
using gausslet::probe::numbers;
using gausslet::probe::put;
using gausslet::probe::word;

void put(const std::vector<Index>& x) {
    std::cout << ' ' << x.size();
    for (const Index i : x)
        std::cout << ' ' << i;
}
template <RealScalar Real> void put(const std::vector<Real>& x) {
    std::cout << ' ' << x.size();
    for (const Real& v : x)
        put(v);
}
template <RealScalar Real> void put(linalg::ConstVectorView<Real> x) {
    std::cout << ' ' << x.size();
    for (Index i = 0; i < x.size(); ++i)
        put(x(i));
}

template <RealScalar Real> io::SystemInput<Real> read_system() {
    io::SystemInput<Real> input;
    const Index nuclei = count(0, 100);
    Index electrons = 0;
    for (Index a = 0; a < nuclei; ++a) {
        const int z = static_cast<int>(count(1, 118));
        electrons += z;
        io::Atom<Real> atom;
        atom.element = std::string(system::element_symbol(z));
        for (Real& x : atom.position)
            x = number<Real>();
        input.geometry.atoms.push_back(std::move(atom));
    }
    input.multiplicity = 1 + electrons % 2;
    return input;
}

template <RealScalar Real> ProductRequest<Real> read_request() {
    ProductRequest<Real> r{number<Real>(), number<Real>(), number<Real>(), Real(1), {}, {0}, {}};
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
    return r;
}

// A plan cannot be made or changed by a caller, and the types belong together.
template <class Real, class Work>
concept Planned = requires { typename ProductPlan<Real, Work>; };
template <class Real, class Work>
concept Prepared = requires { typename ProductFactors<Real, Work>; };
using Plan64 = ProductPlan<Binary64, Binary64>;
using Factors64 = ProductFactors<Binary64, Binary64>;
static_assert(
    !std::is_aggregate_v<Plan64> && !std::is_default_constructible_v<Plan64> &&
    !std::is_constructible_v<Plan64, gausslet_product::detail::PlanParts<Binary64, Binary64>>);
static_assert(std::is_same_v<decltype(std::declval<Plan64&>().sizes()), const ProductSizes&> &&
              std::is_same_v<decltype(std::declval<Plan64&>().axes()),
                             const std::array<AxisPlan<Binary64, Binary64>, 3>&> &&
              std::is_same_v<decltype(std::declval<Plan64&>().sum()),
                             const gausslet::GaussianSum<Binary64>&>);
// A failed assignment could leave a plan with vectors of different lengths.
static_assert(!std::is_copy_assignable_v<Plan64> && !std::is_move_assignable_v<Plan64> &&
              !std::is_copy_assignable_v<Factors64> && !std::is_move_assignable_v<Factors64> &&
              !std::is_constructible_v<OneBody<Binary64, Binary64>, const Factors64> &&
              !std::is_constructible_v<Interaction<Binary64, Binary64>, const Factors64>);
static_assert(Planned<Binary32, Binary64> && Prepared<Binary32, Binary64> &&
              !Planned<Binary64, Binary32> && !Prepared<Binary64, Binary32> &&
              !Prepared<Binary32, Binary32>);
static_assert(!std::is_move_constructible_v<KineticInverse<Binary64, Binary64>>);
// Views of factors only from an object that stays.
template <class Factors>
concept Viewed = requires(Factors&& x) { std::forward<Factors>(x).kinetic(0); } ||
                 requires(Factors&& x) { std::forward<Factors>(x).gaussian(0, 0, 0); } ||
                 requires(Factors&& x) { std::forward<Factors>(x).attraction(0, 0); } ||
                 requires(Factors&& x) { std::forward<Factors>(x).pair(0, 0); };
static_assert(Viewed<const Factors64&> && !Viewed<Factors64> && !Viewed<const Factors64>);

template <RealScalar Real, RealScalar Work> class Probe {
  public:
    explicit Probe(gausslet::Line<Work> line) : line_(std::move(line)) {}

    void run() {
        for (std::string name; std::cin >> name;) {
            // All arguments are read before the call that may refuse them.
            try {
                command(name);
            } catch (const Error& e) {
                std::cout << "error " << to_string(e.kind()) << ' ' << e.what();
            }
            std::cout << std::endl;
        }
    }

  private:
    using Vector = linalg::Vector<Real>;

    const ProductPlan<Real, Work>& plan() const {
        if (!plan_)
            throw Error(ErrorKind::invalid_input, "Probe without a plan");
        return *plan_;
    }
    const ProductFactors<Real, Work>& factors() const {
        if (!factors_)
            throw Error(ErrorKind::invalid_input, "Probe without factors");
        return *factors_;
    }

    static Vector read_vector() {
        const std::vector<Real> x = numbers<Real>();
        Vector result(static_cast<Index>(x.size()));
        for (std::size_t i = 0; i < x.size(); ++i)
            result(static_cast<Index>(i)) = x[i];
        return result;
    }

    void put_plan() const {
        const auto& p = plan();
        for (const auto& axis : p.axes()) {
            put(axis.map.centers);
            put(axis.map.cores);
            put(*axis.map.strength);
            put(axis.map.spacing);
            put(axis.map.offset);
            std::cout << ' ' << axis.sites.first << ' ' << axis.sites.last;
            put(axis.center);
            put(axis.distances);
            put(axis.projections);
            put(axis.projection);
        }
        for (const Index s : p.sets())
            std::cout << ' ' << s;
        put(p.sum().exponents);
        put(p.sum().weights);
        for (const Real& x :
             {p.sum().step, p.sum().node, p.sum().alias, p.sum().merged, p.sum().rounding})
            put(x);
        std::cout << ' ' << p.charged_axis() << ' ' << p.groups().size();
        for (const auto& group : p.groups())
            put(group);
        const auto& s = p.sizes();
        for (const Index x : {s.functions, s.factor_bytes, s.grouped_bytes, s.workspace_bytes,
                              s.dense_bytes, s.operations})
            std::cout << ' ' << x;
    }

    void put_array(const gausslet::OneBody<Real, Work>& x) const {
        std::cout << ' ' << x.size << ' ' << x.records.size();
        for (const auto& record : x.records)
            put(record);
        for (const Real& v : x.values)
            put(v);
    }

    std::vector<AxisFactors<Real, Work>> sets() const {
        std::vector<AxisFactors<Real, Work>> result;
        for (std::size_t i = 0; i < 3; ++i)
            if (plan().sets()[i] == static_cast<Index>(result.size()))
                result.push_back(factors().axis(i));
        return result;
    }

    using Sets = std::vector<AxisFactors<Real, Work>>;
    using Pairs = std::vector<gausslet::PairFactors<Real, Work>>;
    Pairs pairs() const {
        Pairs result;
        for (std::size_t i = 0; i < 3 && factors().has_interaction(); ++i)
            if (plan().sets()[i] == static_cast<Index>(result.size()))
                result.push_back(factors().pairs(i));
        return result;
    }
    void replace_factors(const Sets& all, const Pairs& other) {
        factors_ = std::make_unique<const ProductFactors<Real, Work>>(plan(), line_, all, other);
    }
    void replace_factors(const Sets& all) {
        if (factors().has_interaction())
            return replace_factors(all, pairs());
        factors_ = std::make_unique<const ProductFactors<Real, Work>>(plan(), line_, all);
    }

    static gausslet::OneBody<Real, Work>& array(Sets& all, const std::string& kind,
                                                std::size_t set) {
        auto& one = all.at(set);
        return kind == "kinetic" ? one.kinetic : kind == "overlap" ? one.overlap : one.gaussian;
    }

    // Another estimate of one matrix, by its parts.
    void declare() {
        const std::string kind = word();
        const auto set = static_cast<std::size_t>(count());
        const auto matrix = static_cast<std::size_t>(count());
        Quadrature<Work> record{};
        for (Work* x : {&record.scale, &record.rounding, &record.alternation})
            *x = number<Work>();
        Sets all = sets();
        array(all, kind, set).records.at(matrix) = record;
        replace_factors(std::move(all));
    }

    // Declared values in one matrix of a set of factors.
    void inject() {
        const std::string kind = word();
        const auto set = static_cast<std::size_t>(count());
        const auto matrix = static_cast<std::size_t>(count());
        const std::vector<Real> values = numbers<Real>();
        const Work error = number<Work>();
        auto all = sets();
        auto& x = array(all, kind, set);
        const std::size_t size = static_cast<std::size_t>(x.size * x.size);
        if (values.size() != size || matrix >= x.records.size())
            throw std::runtime_error("Injected matrix of the wrong size");
        std::copy(values.begin(), values.end(),
                  x.values.begin() + static_cast<std::ptrdiff_t>(matrix * size));
        Quadrature<Work> record{};
        record.scale = Work(1);
        record.rounding = error;
        x.records[matrix] = record;
        replace_factors(std::move(all));
    }

    // The same for the pair factor of one term, and for the weights of one set.
    void inject_pair() {
        const auto set = static_cast<std::size_t>(count());
        const auto term = static_cast<std::size_t>(count());
        const std::vector<Real> values = numbers<Real>();
        const Work error = number<Work>();
        Pairs all = pairs();
        auto& x = all.at(set);
        const std::size_t size = static_cast<std::size_t>(x.size * x.size);
        if (values.size() != size || term >= x.records.size())
            throw std::runtime_error("Injected matrix of the wrong size");
        std::copy(values.begin(), values.end(),
                  x.values.begin() + static_cast<std::ptrdiff_t>(term * size));
        x.records[term] = {};
        x.records[term].sum.scale = Work(1);
        x.records[term].sum.rounding = error;
        replace_factors(sets(), all);
    }
    void inject_weights() {
        const auto set = static_cast<std::size_t>(count());
        const std::vector<Real> values = numbers<Real>();
        const Work error = number<Work>();
        Sets all = sets();
        all.at(set).weights = values;
        all.at(set).weight_record = {};
        all.at(set).weight_record.scale = Work(1);
        all.at(set).weight_record.rounding = error;
        replace_factors(all);
    }

    // The plan with a sum that no request gives, by the internal entry. The numbers that
    // describe the error of a sum are zero, because it stands for itself.
    void give_sum() {
        auto p = parts();
        p.sum = {};
        p.sum.exponents = numbers<Real>();
        p.sum.weights = numbers<Real>();
        if (p.sum.exponents.empty() || p.sum.exponents.size() != p.sum.weights.size())
            throw std::runtime_error("Sum without a weight for each exponent");
        factors_.reset();
        plan_.emplace(gausslet_product::detail::Planner::complete(std::move(p)));
    }

    void put_interaction() const {
        const auto& s = plan().sizes();
        const Pairs all = pairs();
        const Sets one = sets();
        std::cout << ' ' << s.pair_bytes << ' ' << s.interaction_operations << ' ' << all.size();
        for (std::size_t k = 0; k < all.size(); ++k) {
            put(one[k].weights);
            put(one[k].weight_record);
            std::cout << ' ' << all[k].size << ' ' << all[k].exponents;
            for (const auto& record : all[k].records)
                put(record.sum);
            for (const Real& v : all[k].values)
                put(v);
        }
    }

    // Lowest root of h by a small subspace, preconditioned by GPB-EQ-008.
    // `locked` holds lower roots that are kept out, `even` the axes on which the vector
    // is made even.
    struct Root {
        Vector c, hc;
        Real energy;
        Index steps;
    };
    Root lowest(const std::string& start, const Real& tolerance, const linalg::Matrix<Real>& locked,
                Index roots, const std::array<bool, 3>& even) const {
        const auto& p = plan();
        const Index n = p.sizes().functions, limit = 24;
        const OneBody<Real, Work> h(factors());
        const KineticInverse<Real, Work> inverse(factors());
        Workspace<Real> workspace(p);
        linalg::Matrix<Real> basis(n, limit), image(n, limit);
        Vector r(n), next(n), c(n), hc(n);
        const auto confine = [&](Vector& x) {
            mirror(x, even);
            if (roots > 0)
                orthogonalize(locked, roots, x);
        };
        const auto site = [&](Index i) -> std::array<Index, 3> {
            const Index nx = p.axes()[0].size(), ny = p.axes()[1].size();
            return {i % nx, i / nx % ny, i / nx / ny};
        };
        if (start == "sites") { // one function next to each nucleus
            for (const auto& position : p.positions()) {
                std::array<Index, 3> best{0, 0, 0};
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const auto& x = factors().axis(axis).sites;
                    for (std::size_t j = 0; j < x.size(); ++j)
                        if (math::abs(Real(x[j].value - position[axis])) <
                            math::abs(Real(x[static_cast<std::size_t>(best[axis])].value -
                                           position[axis])))
                            best[axis] = static_cast<Index>(j);
                }
                r(best[0] + p.axes()[0].size() * (best[1] + p.axes()[1].size() * best[2])) =
                    Real(1);
            }
        } else { // a broad positive function
            for (Index i = 0; i < n; ++i) {
                const auto s = site(i);
                Real value(1), square(1);
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const auto j = static_cast<std::size_t>(s[axis]);
                    const Real& x = factors().axis(axis).sites[j].value;
                    value *= factors().axis(axis).weights[j];
                    square += x * x;
                }
                r(i) = value / square;
            }
        }
        inverse.apply(Real(1), r, next, workspace);
        confine(next);
        Real energy(0), residual(0);
        Index size = 0, steps = 0;
        for (;; ++steps) {
            if (steps == 200)
                throw Error(ErrorKind::not_converged, "Lowest root not converged");
            orthogonalize(basis, size, next);
            for (Index i = 0; i < n; ++i)
                basis(i, size) = next(i);
            h.apply(next, hc, workspace);
            for (Index i = 0; i < n; ++i)
                image(i, size) = hc(i);
            ++size;
            linalg::Matrix<Real> small(size, size);
            Vector values(size);
            linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1),
                             std::as_const(basis).block(0, 0, n, size),
                             std::as_const(image).block(0, 0, n, size), Real(0), small.view());
            linalg::symmetric_eigen(small.view(), values.view());
            energy = values(0);
            combine(basis, size, small, c);
            combine(image, size, small, hc);
            for (Index i = 0; i < n; ++i)
                r(i) = hc(i) - energy * c(i);
            for (Index k = 0; k < roots; ++k) { // what a lower root takes, by its own error
                const linalg::ConstVectorView<Real> x(locked.data() + k * n, n, 1);
                Real part(0);
                for (Index i = 0; i < n; ++i)
                    part += x(i) * r(i);
                for (Index i = 0; i < n; ++i)
                    r(i) -= part * x(i);
            }
            residual = math::sqrt(dot(r, r));
            if (residual <= tolerance)
                break;
            if (size == limit) {
                for (Index i = 0; i < n; ++i) {
                    basis(i, 0) = c(i);
                    image(i, 0) = hc(i);
                }
                size = 1;
            }
            inverse.apply(math::max(Real(-energy), Real(Real(1) / 8)), r, next, workspace);
            confine(next);
        }
        const Real norm = math::sqrt(dot(c, c));
        for (Index i = 0; i < n; ++i)
            c(i) /= norm;
        h.apply(c, hc, workspace);
        return {std::move(c), std::move(hc), energy, steps + 1};
    }

    void mirror(Vector& x, const std::array<bool, 3>& even) const {
        const Index nx = plan().axes()[0].size(), ny = plan().axes()[1].size();
        for (std::size_t axis = 0; axis < 3; ++axis)
            for (Index i = 0; even[axis] && i < x.size(); ++i) {
                std::array<Index, 3> s{i % nx, i / nx % ny, i / nx / ny};
                s[axis] = plan().axes()[axis].size() - 1 - s[axis];
                const Index j = s[0] + nx * (s[1] + ny * s[2]);
                if (i < j)
                    x(i) = x(j) = Real(x(i) + x(j)) / 2;
            }
    }

    void solve() {
        const std::string start = word();
        const Real tolerance = number<Real>();
        const auto [c, hc, energy, steps] =
            lowest(start, tolerance, linalg::Matrix<Real>(1, 1), 0, {false, false, false});
        Workspace<Real> workspace(plan());
        Vector r(c.size());
        OneBody<Real, Work>(factors()).kinetic(c, r, workspace);
        std::cout << "solve " << steps;
        put(std::as_const(c).view());
        put(std::as_const(hc).view());
        put(std::as_const(r).view());
        const linalg::Vector<Work> rounding =
            one_body_rounding(factors(), std::as_const(c).view(), workspace);
        put(rounding.view());
    }

    // Charges of the lowest roots of h that are even on the given axes, each with two
    // electrons, and what belongs to them.
    void density() {
        const Index roots = count(1, 4);
        std::array<bool, 3> even;
        for (bool& x : even)
            x = count(0, 1) == 1;
        const Real tolerance = number<Real>();
        const Index n = plan().sizes().functions;
        linalg::Matrix<Real> locked(n, roots);
        Vector charges(n), image(n);
        std::cout << "density";
        for (Index k = 0; k < roots; ++k) {
            const Root root = lowest(k == 0 ? "sites" : "smooth", tolerance, locked, k, even);
            put(root.energy);
            for (Index i = 0; i < n; ++i) {
                locked(i, k) = root.c(i);
                charges(i) += 2 * root.c(i) * root.c(i);
            }
        }
        Workspace<Real> workspace(plan());
        Interaction<Real, Work>(factors()).apply(charges, image, workspace);
        put(std::as_const(charges).view());
        put(std::as_const(image).view());
        const auto e = interaction_errors(factors(), std::as_const(charges).view(),
                                          std::as_const(charges).view());
        put(e.weights);
        put(e.interaction);
        put(one_body_errors(factors()).attraction);
    }

    static Real dot(const Vector& a, const Vector& b) {
        Real sum(0);
        for (Index i = 0; i < a.size(); ++i)
            sum += a(i) * b(i);
        return sum;
    }
    static void combine(const linalg::Matrix<Real>& vectors, Index size,
                        const linalg::Matrix<Real>& turn, Vector& result) {
        const Index n = result.size();
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(1),
                         vectors.block(0, 0, n, size), turn.block(0, 0, size, 1), Real(0),
                         linalg::MatrixView<Real>(result.data(), n, 1, n));
    }
    static void orthogonalize(const linalg::Matrix<Real>& basis, Index size, Vector& x) {
        const Index n = x.size();
        for (int pass = 0; pass < 3; ++pass) {
            if (size > 0) {
                linalg::Matrix<Real> overlap(size, 1);
                const linalg::MatrixView<Real> vector(x.data(), n, 1, n);
                linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1),
                                 basis.block(0, 0, n, size), vector, Real(0), overlap.view());
                linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(-1),
                                 basis.block(0, 0, n, size), std::as_const(overlap).view(), Real(1),
                                 vector);
            }
            const Real norm = math::sqrt(dot(x, x));
            for (Index i = 0; i < n; ++i)
                x(i) /= norm;
        }
    }

    // One buffer of the workspace, moved by one element, as input or output.
    void shared(const std::string& kind, linalg::ConstVectorView<Real> in,
                linalg::VectorView<Real> out, Workspace<Real>& workspace) const {
        using gausslet_product::detail::Scratch;
        const std::size_t cut = kind.find('-');
        const std::string action = kind.substr(0, cut), role = kind.substr(cut + 1);
        Real* buffer =
            role.ends_with("first") ? Scratch::first(workspace) : Scratch::second(workspace);
        const linalg::VectorView<Real> x(buffer, in.size(), 1);
        if (role.starts_with("in"))
            in = x;
        else
            out = x;
        if (action == "apply")
            OneBody<Real, Work>(factors()).apply(in, out, workspace);
        else if (action == "kinetic")
            OneBody<Real, Work>(factors()).kinetic(in, out, workspace);
        else if (action == "inverse")
            KineticInverse<Real, Work>(factors()).apply(Real(1), in, out, workspace);
        else if (action == "rounding")
            one_body_rounding(factors(), in, workspace);
        else if (action == "interaction")
            Interaction<Real, Work>(factors()).apply(in, out, workspace);
        else if (action == "interactionrounding")
            interaction_rounding(factors(), in, workspace);
        else
            throw std::runtime_error("Unknown action " + action);
    }

    // What an action allocates when all its objects exist.
    void count_allocations() const {
        if (!allocations()) {
            std::cout << "allocations uncounted";
            return;
        }
        const Index n = plan().sizes().functions;
        Workspace<Real> workspace(plan());
        Vector in(n), out(n);
        in(0) = Real(1);
        const OneBody<Real, Work> h(factors());
        const KineticInverse<Real, Work> inverse(factors());
        const Real shift(1);
        const auto run = [&](const auto& action) -> Index {
            action();
            const Index before = *allocations();
            action();
            return *allocations() - before;
        };
        const Index apply = run([&] { h.apply(in, out, workspace); });
        const Index kinetic = run([&] { h.kinetic(in, out, workspace); });
        const Index inverted = run([&] { inverse.apply(shift, in, out, workspace); });
        std::cout << "allocations " << apply << ' ' << kinetic << ' ' << inverted;
        if (factors().has_interaction()) {
            const Interaction<Real, Work> v(factors());
            std::cout << ' ' << run([&] { v.apply(in, out, workspace); });
        }
    }

    // Adding the interaction leaves the first object as it is, also after a refusal, and
    // the second one does not need it. References of the caller reach neither.
    void added() const {
        const Vector in = read_vector();
        Vector out(in.size());
        Workspace<Real> workspace(plan());
        auto first = std::make_unique<const ProductFactors<Real, Work>>(factors());
        const OneBody<Real, Work> h(*first);
        const auto show = [&](const auto& action) {
            action.apply(in, out, workspace);
            put(std::as_const(out).view());
        };
        std::cout << "added";
        show(h);
        const ProductFactors<Real, Work> second = add_interaction(*first);
        show(h);
        std::cout << ' ' << first->has_interaction() << ' ' << second.has_interaction();
        const Interaction<Real, Work> v(second);
        show(v);
        first.reset();
        show(OneBody<Real, Work>(second));
        show(v);
        // From given arrays the basis has to be made again.
        const ProductFactors<Real, Work> given(plan(), line_, sets());
        const ProductFactors<Real, Work> third = add_interaction(given);
        show(Interaction<Real, Work>(third));
        Pairs all;
        for (std::size_t i = 0; i < 3; ++i)
            if (plan().sets()[i] == static_cast<Index>(all.size()))
                all.push_back(second.pairs(i));
        const ProductFactors<Real, Work> fourth(plan(), line_, sets(), all);
        for (auto& x : all) {
            for (Real& value : x.values)
                value = Real(7);
            for (auto& record : x.records)
                record.sum.rounding = Work(7);
        }
        show(Interaction<Real, Work>(fourth));
        put(fourth.pair_record(0, 0).sum);
        put(second.pair_record(0, 0).sum);
    }

    // The caller keeps references to all it gives away, and writes through them. The
    // second object comes from the integrals and shows its line only.
    void kept() const {
        const Vector in = read_vector();
        Vector out(in.size());
        Workspace<Real> workspace(plan());
        Sets all = sets();
        gausslet::Line<Work> line = line_, other = line_;
        std::vector<Work*> numbers;
        for (auto* x : {&line, &other})
            for (auto* y : {&x->weighted, &x->expansion.storage, &x->metric.values})
                numbers.push_back(&y->front());
        auto& set = all.front();
        const ProductFactors<Real, Work> given(plan(), std::move(line), std::move(all));
        const ProductFactors<Real, Work> made = prepare_one_body(plan(), std::move(other));
        const OneBody<Real, Work> h(given);
        for (Work* x : numbers)
            *x = Work(7);
        set.sites[0].value = set.weights[0] = Real(7);
        for (auto* x : {&set.overlap, &set.kinetic, &set.gaussian}) {
            x->records[0].rounding = Work(7);
            for (Real& value : x->values)
                value = Real(7);
        }
        h.apply(in, out, workspace);
        std::cout << "kept";
        put(std::as_const(out).view());
        const auto e = one_body_errors(given);
        for (const Work& x : {e.kinetic, e.metric, e.attraction})
            put(x);
        for (const Real& x : {given.axis(0).sites[0].value, given.axis(0).weights[0],
                              factors().axis(0).sites[0].value, factors().axis(0).weights[0]})
            put(x);
        for (const auto* x : {&given.line(), &made.line(), &line_})
            for (const auto* y : {&x->weighted, &x->expansion.storage, &x->metric.values})
                put(y->front());
    }

    // What a plan is made of, for the plans that no request gives.
    gausslet_product::detail::PlanParts<Real, Work> parts() const {
        const auto& p = plan();
        return {p.charges(), p.positions(), p.axes(), p.sum(), p.accuracy()};
    }

    // Forbidden arguments of an action.
    void misuse(const std::string& kind) {
        const Index n = plan().sizes().functions;
        Workspace<Real> workspace(plan());
        Vector in(n + 1), out(n + 1), twice(2 * n);
        in(0) = Real(1);
        const linalg::ConstVectorView<Real> good(in.data(), n, 1);
        const linalg::VectorView<Real> result(out.data(), n, 1);
        const OneBody<Real, Work> h(factors());
        if (kind == "long-input")
            h.apply(in, result, workspace);
        else if (kind == "short-output")
            h.apply(good, linalg::VectorView<Real>(out.data(), n - 1, 1), workspace);
        else if (kind == "same")
            h.apply(good, linalg::VectorView<Real>(in.data(), n, 1), workspace);
        else if (kind == "overlap")
            h.apply(good, linalg::VectorView<Real>(in.data() + 1, n, 1), workspace);
        else if (kind == "increment")
            h.apply(linalg::ConstVectorView<Real>(twice.data(), n, 2), result, workspace);
        else if (kind == "workspace") {
            auto other = parts();
            other.axes[2].sites.last += 1;
            Workspace<Real> wrong(gausslet_product::detail::Planner::complete(other));
            h.apply(good, result, wrong);
        } else if (kind == "kinetic-overlap")
            h.kinetic(good, linalg::VectorView<Real>(in.data() + 1, n, 1), workspace);
        else if (kind == "inverse-overlap")
            KineticInverse<Real, Work>(factors()).apply(
                Real(1), good, linalg::VectorView<Real>(in.data() + 1, n, 1), workspace);
        else if (kind.starts_with("workspace-"))
            shared(kind.substr(10), good, result, workspace);
        else if (kind == "one-set-less" || kind == "one-set-more" || kind == "one-array-less" ||
                 kind == "one-site-less") {
            Sets all = sets();
            if (kind == "one-set-less")
                all.pop_back();
            else if (kind == "one-set-more")
                all.push_back(AxisFactors<Real, Work>(all.back()));
            else if (kind == "one-array-less")
                all.back().gaussian.records.pop_back();
            else
                all.back().sites.pop_back();
            replace_factors(std::move(all));
        } else if (kind.starts_with("pairs-")) {
            Pairs all = pairs();
            if (all.empty())
                throw Error(ErrorKind::invalid_input, "Probe without pair factors");
            auto& x = all.back();
            if (kind == "pairs-none")
                all.clear();
            else if (kind == "pairs-set")
                all.pop_back();
            else if (kind == "pairs-more")
                all.push_back(gausslet::PairFactors<Real, Work>(all.back()));
            else if (kind == "pairs-record")
                x.records.pop_back();
            else if (kind == "pairs-value")
                x.values.pop_back();
            else if (kind == "pairs-size")
                ++x.size;
            else if (kind == "pairs-terms")
                --x.exponents;
            else if (kind == "pairs-nan")
                x.values.back() = -math::log(Real(0));
            else if (kind == "pairs-error")
                x.records.back().sum.omitted = Work(-1);
            else if (kind.starts_with("pairs-part-")) {
                auto& r = x.records.back();
                const std::array<Work*, 7> parts{&r.inner_alternation,
                                                 &r.outer_alternation,
                                                 &r.inner_refinement,
                                                 &r.outer_refinement,
                                                 &r.comparison,
                                                 &r.asymmetry,
                                                 &r.before};
                const auto k = static_cast<std::size_t>(std::stoi(kind.substr(11)));
                *parts.at(k / 2) = k % 2 == 0 ? Work(-1) : Work(-math::log(Work(0)));
            } else
                throw std::runtime_error("Unknown misuse " + kind);
            replace_factors(sets(), all);
        } else if (kind.starts_with("v-")) {
            const Interaction<Real, Work> v(factors());
            if (kind == "v-same")
                v.apply(good, linalg::VectorView<Real>(in.data(), n, 1), workspace);
            else if (kind == "v-overlap")
                v.apply(good, linalg::VectorView<Real>(in.data() + 1, n, 1), workspace);
            else if (kind == "v-long")
                v.apply(in, result, workspace);
            else if (kind == "v-errors")
                interaction_errors<Real, Work>(factors(), good, in);
            else
                throw std::runtime_error("Unknown misuse " + kind);
        } else if (kind == "site" || kind == "site-error" || kind == "weight" ||
                   kind == "weight-error") {
            Sets all = sets();
            auto& set = all.back();
            if (kind == "site")
                set.sites.back().value = -math::log(Real(0));
            else if (kind == "site-error")
                set.sites.back().error = Real(-1);
            else if (kind == "weight")
                set.weights.back() = -math::log(Real(0));
            else
                set.weight_record.rounding = Work(-1);
            replace_factors(std::move(all));
        } else if (kind == "moved-workspace") {
            const Workspace<Real> other = std::move(workspace);
            h.kinetic(good, result, workspace);
        } else if (kind == "neighbors") // allowed: the vectors only touch
            h.apply(linalg::ConstVectorView<Real>(twice.data(), n, 1),
                    linalg::VectorView<Real>(twice.data() + n, n, 1), workspace);
        else
            throw std::runtime_error("Unknown misuse " + kind);
        std::cout << "misuse";
    }

    // Wall times in microseconds, for the record only.
    void pilot(bool interaction) {
        using Clock = std::chrono::steady_clock;
        const auto time = [](const auto& work) -> Index {
            const Clock::time_point start = Clock::now();
            work();
            return std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - start)
                .count();
        };
        const Index preparation = time([&] { prepare(); });
        std::optional<const ProductFactors<Real, Work>> pairs;
        const Index addition =
            interaction ? time([&] { pairs.emplace(add_interaction(factors())); }) : 0;
        Workspace<Real> workspace(plan());
        Vector in(plan().sizes().functions), out(plan().sizes().functions);
        for (Index i = 0; i < in.size(); ++i)
            in(i) = Real(1);
        const OneBody<Real, Work> h(factors());
        h.apply(in, out, workspace);
        const Index action = time([&] { h.apply(in, out, workspace); });
        std::cout << "pilot " << plan().sizes().functions << ' ' << plan().terms() << ' '
                  << preparation << ' ' << action;
        if (interaction) {
            const Interaction<Real, Work> v(*pairs);
            v.apply(in, out, workspace);
            std::cout << ' ' << addition << ' ' << time([&] { v.apply(in, out, workspace); });
        }
    }

    void prepare() {
        factors_.reset(new const ProductFactors<Real, Work>(prepare_one_body(plan(), line_)));
    }

    void command(const std::string& name) {
        if (name == "plan") {
            factors_.reset();
            plan_.reset();
            const auto input = read_system<Real>();
            const auto request = read_request<Real>();
            const auto molecule = system::make_molecule(input);
            plan_.emplace(gausslet_product::plan<Work>(molecule, request));
            std::cout << name;
            put_plan();
            put(system::nuclear_repulsion_energy(molecule));
        } else if (name == "drop") { // the same maps without one nucleus
            auto p = parts();
            const auto a = static_cast<std::ptrdiff_t>(count());
            p.charges.erase(p.charges.begin() + a);
            p.positions.erase(p.positions.begin() + a);
            for (std::size_t i = 0; i < 3; ++i) {
                auto& axis = p.axes[i];
                axis.center.erase(axis.center.begin() + a);
                axis.distances.erase(axis.distances.begin() + a);
                axis.projections.clear();
                axis.projection.clear();
                for (const auto& position : p.positions) {
                    const Real& x = position[i];
                    const auto old = std::find(axis.projections.begin(), axis.projections.end(), x);
                    axis.projection.push_back(old - axis.projections.begin());
                    if (old == axis.projections.end())
                        axis.projections.push_back(x);
                }
            }
            factors_.reset();
            plan_.emplace(gausslet_product::detail::Planner::complete(std::move(p)));
            std::cout << name;
            put_plan();
        } else if (name == "prepare") {
            prepare();
            std::cout << name;
            const auto all = sets();
            std::cout << ' ' << all.size();
            for (const auto& set : all) {
                std::cout << ' ' << set.sites.size();
                for (const auto& x : set.sites) {
                    put(x.value);
                    put(x.error);
                }
                put_array(set.overlap);
                put_array(set.kinetic);
                put_array(set.gaussian);
            }
        } else if (name == "summary") { // what the fields need, for large sets
            prepare();
            std::cout << name;
            const auto all = sets();
            std::cout << ' ' << all.size();
            for (const auto& set : all) {
                std::cout << ' ' << set.sites.size();
                put_array(set.overlap);
                put(set.kinetic.records[0]);
                std::cout << ' ' << set.gaussian.records.size();
                for (Index k = 0; k < static_cast<Index>(set.gaussian.records.size()); ++k) {
                    put(set.gaussian.records[static_cast<std::size_t>(k)]);
                    for (Index i = 0; i < set.gaussian.size; ++i)
                        put(set.gaussian(i, i, k));
                }
            }
        } else if (name == "prepare-only") {
            prepare();
            std::cout << name;
        } else if (name == "inject") {
            inject();
            std::cout << name;
        } else if (name == "declare") {
            declare();
            std::cout << name;
        } else if (name == "sum") {
            give_sum();
            std::cout << name;
            put_plan();
        } else if (name == "interact" || name == "interact-only") {
            factors_.reset(new const ProductFactors<Real, Work>(add_interaction(factors())));
            std::cout << name;
            if (name == "interact")
                put_interaction();
        } else if (name == "interaction-summary") { // what the fields need, for large sets
            std::cout << name;
            const Pairs all = pairs();
            const Sets one = sets();
            std::cout << ' ' << all.size();
            for (std::size_t k = 0; k < all.size(); ++k) {
                put(one[k].weights);
                put(one[k].weight_record);
                put_array(one[k].overlap);
                for (Index q = 0; q < all[k].exponents; ++q) {
                    put(all[k].records[static_cast<std::size_t>(q)].sum);
                    for (Index i = 0; i < all[k].size; ++i)
                        put(all[k](i, i, q));
                }
            }
        } else if (name == "blank-pairs") { // for injected values, without any integral
            const Sets one = sets();
            Pairs all;
            for (const auto& set : one) {
                const Index n = set.overlap.size, terms = plan().terms();
                all.push_back(
                    {n, terms, std::vector<Real>(static_cast<std::size_t>(terms * n * n)),
                     std::vector<gausslet::PairRecord<Work>>(static_cast<std::size_t>(terms))});
            }
            replace_factors(one, all);
            std::cout << name;
        } else if (name == "inject-pair") {
            inject_pair();
            std::cout << name;
        } else if (name == "inject-weights") {
            inject_weights();
            std::cout << name;
        } else if (name == "check-weights") {
            const Index first = count();
            const std::vector<Real> weights = numbers<Real>();
            const std::vector<Work> ratios = numbers<Work>();
            gausslet_product::detail::check_weights(weights, ratios, number<Work>(), first);
            std::cout << name;
        } else if (name == "check-products") {
            std::array<std::vector<Real>, 3> w;
            for (auto& x : w)
                x = numbers<Real>();
            gausslet_product::detail::check_weight_products<Real>({&w[0], &w[1], &w[2]});
            std::cout << name;
        } else if (name == "pair") {
            const auto axis = static_cast<std::size_t>(count());
            const Real value = factors().pair(axis, count())(0, 0);
            std::cout << name;
            put(value);
        } else if (name == "added") {
            added();
        } else if (name == "density") {
            density();
        } else if (name == "interaction") {
            const Vector in = read_vector();
            Vector out(in.size());
            Workspace<Real> workspace(plan());
            Interaction<Real, Work>(factors()).apply(in, out, workspace);
            std::cout << name;
            put(std::as_const(out).view());
        } else if (name == "interaction-rounding") {
            const Vector in = read_vector();
            Workspace<Real> workspace(plan());
            const linalg::Vector<Work> bound =
                interaction_rounding(factors(), in.view(), workspace);
            std::cout << name << ' ' << interaction_roundings(plan());
            put(bound.view());
        } else if (name == "interaction-errors") {
            const Vector in = read_vector(), other = read_vector();
            const auto e = interaction_errors(factors(), in.view(), other.view());
            std::cout << name;
            put(e.weights);
            put(e.interaction);
        } else if (name == "allocations") {
            count_allocations();
        } else if (name == "kept") {
            kept();
        } else if (name == "attraction") {
            const Index term = count();
            const auto group = static_cast<std::size_t>(count());
            const Real weight = factors().attraction(term, group).weight;
            std::cout << name;
            put(weight);
        } else if (name == "charge") {
            const Real charge = factors().charge(count());
            std::cout << name;
            put(charge);
        } else if (name == "alias") { // the shift is an element of the output
            const Real shift = number<Real>();
            const Vector in = read_vector();
            const Index place = count(0, in.size() - 1);
            Vector out(in.size());
            Workspace<Real> workspace(plan());
            out(place) = shift;
            KineticInverse<Real, Work>(factors()).apply(out(place), in, out, workspace);
            std::cout << name;
            put(std::as_const(out).view());
        } else if (name == "moved") { // the source of a move is as good as before
            ProductPlan<Real, Work> source = plan();
            const ProductPlan<Real, Work> target = std::move(source);
            plan_.emplace(source);
            std::cout << name;
            put_plan();
            plan_.emplace(target);
        } else if (name == "summands") {
            gausslet_product::detail::check_summands(count());
            std::cout << name;
        } else if (name == "errors") {
            const Work form = number<Work>();
            const auto e = one_body_errors(factors());
            std::cout << name;
            for (const Work& x : {e.kinetic, e.metric, e.attraction, e.form(form)})
                put(x);
        } else if (name == "matrix" || name == "attraction-matrix" ||
                   name == "interaction-matrix") {
            const Index limit = count();
            const auto h = name == "matrix"              ? one_body_matrix(factors(), limit)
                           : name == "attraction-matrix" ? attraction_matrix(factors(), limit)
                                                         : interaction_matrix(factors(), limit);
            std::cout << name << ' ' << h.rows();
            for (Index j = 0; j < h.columns(); ++j)
                for (Index i = 0; i < h.rows(); ++i)
                    put(h(i, j));
        } else if (name == "apply" || name == "kinetic" || name == "inverse") {
            const Real shift = name == "inverse" ? number<Real>() : Real(0);
            const Vector in = read_vector();
            Vector out(in.size());
            Workspace<Real> workspace(plan());
            if (name == "apply")
                OneBody<Real, Work>(factors()).apply(in, out, workspace);
            else if (name == "kinetic")
                OneBody<Real, Work>(factors()).kinetic(in, out, workspace);
            else
                KineticInverse<Real, Work>(factors()).apply(shift, in, out, workspace);
            std::cout << name;
            put(std::as_const(out).view());
        } else if (name == "rounding") {
            const Vector in = read_vector();
            Workspace<Real> workspace(plan());
            const linalg::Vector<Work> bound = one_body_rounding(factors(), in.view(), workspace);
            std::cout << name << ' ' << one_body_roundings(plan());
            put(bound.view());
        } else if (name == "inflation") {
            const Work x = rounding_inflation<Real, Work>(count());
            std::cout << name;
            put(x);
        } else if (name == "solve") {
            solve();
        } else if (name == "misuse") {
            misuse(word());
        } else if (name == "pilot" || name == "interaction-pilot") {
            pilot(name != "pilot");
        } else {
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    gausslet::Line<Work> line_;
    std::optional<ProductPlan<Real, Work>> plan_;
    std::unique_ptr<const ProductFactors<Real, Work>> factors_;
};

template <RealScalar Real, RealScalar Work> void run() {
    Probe<Real, Work>(gausslet::probe::read_line<Work>()).run();
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    establish_numerical_context({bits >= 256 ? bits : 256});
#if defined(MAHOQC_ENABLE_MPFR)
    if (bits >= 256)
        run<MultiPrecision, MultiPrecision>();
    else
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        if (bits == 113)
        run<Binary128, Binary128>();
    else
#endif
        if (bits == 24)
        run<Binary32, Binary64>(); // prepared in binary64, rounded once
    else if (bits == 53)
        run<Binary64, Binary64>();
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

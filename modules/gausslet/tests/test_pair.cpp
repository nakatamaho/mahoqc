#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet/coulomb_sum.hpp"
#include "mahoqc/gausslet/pair.hpp"
#include "probe.hpp"

#include <optional>
#include <sstream>

// Probe of the pair factors. It reads a complete line, then commands with exact
// dyadics, and writes the numbers and records of production as exact dyadics.
// tools/symbolic/pair_gausslet.py owns every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;
using namespace mahoqc::gausslet::probe;
using mahoqc::gausslet::detail::Bound;
using mahoqc::gausslet::detail::Source;
using mahoqc::gausslet::probe::put;

template <RealScalar T> linalg::Matrix<T> matrix(Index rows, Index columns) {
    linalg::Matrix<T> a(rows, columns);
    for (Index j = 0; j < columns; ++j)
        for (Index i = 0; i < rows; ++i)
            a(i, j) = number<T>();
    return a;
}

template <RealScalar T> void put_matrix(const linalg::Matrix<T>& a) {
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            put(a(i, j));
}

template <RealScalar Work> void put(const PairRecord<Work>& r) {
    put(r.sum);
    for (const Work& x :
         {r.sharp_step, r.inner_alternation, r.outer_alternation, r.inner_refinement,
          r.outer_refinement, r.comparison, r.asymmetry, r.before})
        put(x);
    std::cout << ' ' << r.uniform << ' ' << r.local << ' ' << r.compared << ' ' << r.unresolved
              << ' ' << r.row << ' ' << r.column;
}

template <RealScalar Real, RealScalar Work> class Probe {
    using Pairs = mahoqc::gausslet::detail::PairSum<Real, Work>;
    using Primitives = mahoqc::gausslet::detail::Primitives<Work>;

  public:
    explicit Probe(Line<Work> line) : line_(std::move(line)) {}

    void run() {
        for (std::string name; std::cin >> name;) {
            // All arguments are read before the call that may refuse them; a row that
            // was begun before a refusal is dropped.
            std::ostringstream row;
            std::streambuf* const output = std::cout.rdbuf(row.rdbuf());
            try {
                command(name);
            } catch (const Error& e) {
                row.str({});
                row << "error " << to_string(e.kind()) << ' ' << e.what();
            } catch (...) {
                std::cout.rdbuf(output);
                throw;
            }
            std::cout.rdbuf(output);
            std::cout << row.str() << '\n';
        }
    }

  private:
    const MappedBasis<Real, Work>& basis() const {
        if (!basis_)
            throw Error(ErrorKind::invalid_input, "Probe without a basis");
        return *basis_;
    }
    Pairs& pairs() {
        if (!pairs_)
            pairs_.emplace(basis(), roles_[0], roles_[1]);
        return *pairs_;
    }
    const Primitives& primitives() const {
        if (!primitives_)
            throw Error(ErrorKind::invalid_input, "Probe without primitives");
        return *primitives_;
    }

    // Each decision on numbers next to its limit; a refusal is thrown by the
    // function of production itself, or its answer is printed.
    static void decide(const std::string& name) {
        namespace own = mahoqc::gausslet::detail;
        if (name == "terms") {
            const Index terms = count();
            std::cout << "decisions " << name << ' ' << own::few_enough(terms);
            return;
        }
        if (name == "ends") { // root, both distances, both radii
            const Work root = number<Work>(), left = number<Work>(), right = number<Work>();
            const Bound first = number<Bound>(), last = number<Bound>();
            std::cout << "decisions " << name;
            put(own::end_distance<Work>(root, {left, right}, {first, last},
                                        own::unit_bound<Work>()));
            return;
        }
        const Bound x = number<Bound>(), y = number<Bound>(), z = number<Bound>();
        std::cout << "decisions " << name;
        if (name == "position") {
            put(own::root_change(x));
        } else if (name == "interval") {
            std::cout << ' ' << own::resolved_interval(x, y);
        } else if (name == "window") {
            std::cout << ' ' << own::window_suffices(x, y, z);
        } else if (name == "allowance") {
            std::cout << ' ' << own::allowance_fits(x);
        } else if (name == "losses") { // 2^y terms
            std::cout << ' ' << own::losses_fit(Index(1) << own::to_index(y), x);
        } else if (name == "search") { // step, charge without the exponential, share
            const Index window = own::smallest_window(x, [&](Index n) -> bool {
                const Bound v = math::from_integer<Bound>(n) * x;
                return own::window_suffices(Bound(own::fall(v) / v), y, z);
            });
            std::cout << ' ' << window;
        } else {
            throw std::runtime_error("Unknown decision " + name);
        }
    }

    void command(const std::string& name) {
        if (name == "basis") {
            BasisRequest<Real> ask;
            pairs_.reset();
            basis_.reset();
            basis_.emplace(line_, CoordinateMap<Real, Work>(std::move(ask.spec)), ask.first,
                           ask.last, ask.accuracy);
            std::cout << name << ' ' << basis().size() << ' ' << basis().steps() << ' '
                      << basis().halo();
            put(basis().sharp_step());
        } else if (name == "align") {
            std::vector<Real> centers = numbers<Real>(), cores = numbers<Real>();
            const Real strength = number<Real>(), spacing = number<Real>(), margin = number<Real>();
            const auto a = align<Work>(std::move(centers), std::move(cores), strength, spacing);
            const auto range = sites(CoordinateMap<Real, Work>(a.map), margin);
            std::cout << name;
            put(*a.map.strength);
            put(a.map.offset);
            std::cout << ' ' << range.first << ' ' << range.last;
        } else if (name == "sum") {
            const Real tolerance = number<Real>(), range = number<Real>(), last = number<Real>();
            const auto s = coulomb_sum<Work>(SumRequest<Real>{tolerance, range, last});
            std::cout << name;
            for (const Real& x : s.exponents)
                put(x);
        } else if (name == "pairs") {
            const auto x = pair_factors(basis(), numbers<Real>());
            std::cout << name << ' ' << x.size << ' ' << x.exponents;
            for (Index e = 0; e < x.exponents; ++e) {
                put(x.records.at(static_cast<std::size_t>(e)));
                for (Index k = 0; k < x.size; ++k)
                    for (Index i = 0; i < x.size; ++i)
                        put(x(i, k, e));
            }
        } else if (name == "roles") { // declared halos and radii, -1 for none
            for (auto& role : roles_) {
                const Index halo = count();
                const Work radius = number<Work>();
                role = {};
                if (halo >= 0)
                    role.halo = halo;
                if (radius >= 0)
                    role.radius = radius;
            }
            pairs_.reset();
            std::cout << name;
        } else if (name == "attempt") { // one step, whether it is accepted or not
            const Real exponent = number<Real>();
            const bool smallest = count() != 0;
            const int level = static_cast<int>(count(0, 1));
            auto term = pairs().term(exponent, smallest);
            auto x = pairs().attempt(term, 0);
            if (level == 1)
                x = pairs().attempt(term, 1);
            std::cout << name << ' ' << x.accepted;
            put(x.record);
            put_matrix(x.values);
        } else if (name == "side") {
            const int role = static_cast<int>(count(0, 1)), part = static_cast<int>(count(0, 3));
            const auto& s = pairs().side(role, part);
            std::cout << name << ' ' << s.count << ' ' << s.outer;
            for (const auto& x : s.x)
                put(x);
            for (const auto& x : s.radius)
                put(x);
            put_matrix(s.factor);
            put_matrix(s.position);
            put_matrix(s.amplitude);
        } else if (name == "view") { // the inner integral at some outer nodes
            const Real exponent = number<Real>();
            const int part = static_cast<int>(count(0, 3)), level = static_cast<int>(count(0, 1));
            std::vector<Index> nodes;
            for (Index n = count(0, 4096); n > 0; --n)
                nodes.push_back(count());
            auto term = pairs().term(exponent, false);
            const auto x = pairs().view(term, part, level);
            std::cout << name << ' ' << term.window;
            for (const Index p : nodes) {
                const auto q = static_cast<std::size_t>(p);
                std::cout << ' ' << std::binary_search(x.local.begin(), x.local.end(), p);
                put(pairs().side(0, part).x.at(q));
                put(x.hidden.at(q));
                put(x.inside.at(q));
                put(x.window.at(q));
                for (Index k = 0; k < basis().size(); ++k) {
                    put(x.value(k, p));
                    for (const auto& e : x.error)
                        put(e(k, p));
                    put(x.steps.alternation(k, p));
                    put(x.steps.refinement(k, p));
                    put(x.steps.comparison(k, p));
                }
            }
        } else if (name == "nearest") {
            const Index stride = count();
            const std::vector<Work> list = numbers<Work>();
            std::cout << name;
            for (const Work& y : list) {
                const mahoqc::gausslet::detail::Nearest<Work> at(y);
                std::cout << ' ' << at.integer << ' '
                          << mahoqc::gausslet::detail::cell_of(y, stride);
                put(at.rest);
            }
        } else if (name == "primitives") { // of the line, or of given amplitudes
            const Index bits = count(0, 4096);
            Amplitudes<Work> line = line_.expansion;
            if (count(0, 1) != 0) {
                line.width = width();
                line.stages = small_count();
                line.taps.values = numbers<Work>();
                line.storage = numbers<Work>();
                line.taps.first = -(mahoqc::gausslet::detail::size(line.taps.values.size()) / 2);
            }
            primitives_.reset();
            primitives_.emplace(line, number<Work>(), bits);
            const Primitives& x = primitives();
            std::cout << name << ' ' << x.stride() << ' ' << x.reach() << ' ' << x.near();
            for (const Bound& b : {x.beta(), x.left(), x.right(), x.dropped(), x.prepared(),
                                   x.computed(), x.largest(), x.curvature(), x.area()})
                put(b);
            std::cout << ' ' << x.end();
        } else if (name == "function") { // at site zero, y = stride u, with the kept primitives
            const std::vector<Work> list = numbers<Work>();
            const Primitives& x = primitives();
            std::cout << name;
            for (const Work& y : list) {
                std::vector<Work> sums(static_cast<std::size_t>(2 * x.reach() + 1), Work(0));
                x.add(y, Work(1), -x.reach(), sums);
                Work value(0);
                for (Index m = -x.reach(); m <= x.reach(); ++m)
                    value += x.scaled(m) * sums[static_cast<std::size_t>(m + x.reach())];
                put(value);
            }
        } else if (name == "cells") {
            const std::vector<Index> cells = [] {
                std::vector<Index> list;
                for (Index n = count(0, 1 << 20); n > 0; --n)
                    list.push_back(count());
                return list;
            }();
            std::cout << name;
            for (const Index cell : cells) {
                put(primitives().value(cell));
                put(primitives().slope(cell));
            }
        } else if (name == "beyond") {
            const Index first = count(0, 1 << 20), last = count(first, 1 << 20);
            std::cout << name;
            for (Index halo = first; halo <= last; ++halo)
                put(primitives().beyond(halo));
        } else if (name == "gaussian") { // y and its uncertainty; the value as in production
            const std::vector<Bound> list = numbers<Bound>();
            const Bound unit = mahoqc::gausslet::detail::unit_bound<Work>();
            std::cout << name;
            for (std::size_t k = 0; k + 1 < list.size(); k += 2) {
                const mahoqc::gausslet::detail::Charge charge =
                    mahoqc::gausslet::detail::gaussian_charge(
                        list[k], mahoqc::gausslet::detail::fall(list[k]), list[k + 1],
                        mahoqc::gausslet::detail::exponential_units<Work>(), unit);
                put(charge.position);
                put(charge.amplitude);
                put(mahoqc::gausslet::detail::skipped_charge(list[k], list[k + 1]));
            }
        } else if (name == "decisions") { // of production, with injected numbers
            decide(word());
        } else if (name == "steps") { // injected values, sites by nodes
            const Index sites = count(1, 64), nodes = count(1, 64);
            const auto even = matrix<Work>(sites, nodes), odd = matrix<Work>(sites, nodes),
                       value = matrix<Work>(sites, nodes), middle = matrix<Work>(sites, nodes),
                       other = matrix<Work>(sites, nodes);
            std::vector<Index> compared;
            for (Index p = 0; p < nodes; ++p)
                if (count() != 0)
                    compared.push_back(p);
            const mahoqc::gausslet::detail::InnerSteps<Work> x(even, odd, value, middle, other,
                                                               compared);
            std::cout << name;
            for (const auto* a : {&x.alternation, &x.refinement, &x.comparison})
                put_matrix(*a);
        } else if (name == "rounding") { // injected amplitudes and sums
            const Index rows = count(1, 1024), sites = count(1, 64), nodes = count(1, 64);
            const auto amplitudes = matrix<Bound>(rows, sites);
            const auto sums = matrix<Work>(rows, nodes);
            const Index points = count();
            std::cout << name;
            put_matrix(mahoqc::gausslet::detail::local_rounding(
                amplitudes.view(), sums, points, mahoqc::gausslet::detail::unit_bound<Work>()));
        } else if (name == "retry") { // the decision on two injected differences
            const std::vector<Work> differences = numbers<Work>();
            const Work goal = number<Work>();
            struct Result {
                int level;
                PairRecord<Work> record;
                bool accepted;
            };
            const auto x = mahoqc::gausslet::detail::retried(
                [&](int level) {
                    PairRecord<Work> r{};
                    r.sum.alternation = differences.at(static_cast<std::size_t>(level));
                    r.before = r.sum.total();
                    return Result{level, r, mahoqc::gausslet::detail::acceptable(r, goal)};
                },
                [&](const PairRecord<Work>& r) {
                    mahoqc::gausslet::detail::unresolved("injected record", r.sum, goal);
                });
            std::cout << name << ' ' << x.level;
        } else {
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    Line<Work> line_;
    std::optional<MappedBasis<Real, Work>> basis_;
    std::array<mahoqc::gausslet::detail::Role<Work>, 2> roles_;
    std::optional<Pairs> pairs_;
    std::optional<Primitives> primitives_;
};

template <RealScalar Real, RealScalar Work> void run() {
    Probe<Real, Work>(read_line<Work>()).run();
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

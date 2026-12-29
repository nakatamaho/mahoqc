#include "live_memory.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_product/hamiltonian.hpp"
#include "mahoqc/gausslet_scf/determinant.hpp"
#include "mahoqc/gausslet_scf/errors.hpp"
#include "numbers.hpp"
#include "request.hpp"
#include "solving.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <memory>
#include <optional>
#include <type_traits>

// Probe of one closed-shell determinant (G3, part A) and of the solver (part B, solving.hpp). It
// reads a complete line, then commands with exact dyadics, and writes numbers of production only.
// tools/symbolic/determinant_gausslet.py and solve_gausslet.py own every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_scf;
using namespace mahoqc::gausslet_scf::testing;
using gausslet::Quadrature;
using gausslet_product::AxisFactors;
using gausslet_product::Interaction;
using gausslet_product::OneBody;
using gausslet_product::ProductPlan;
using gausslet_product::testing::read_request;
using gausslet_product::testing::read_system;

// No field from factors that end with the statement.
using Factors64 = ProductFactors<Binary64, Binary64>;
using Field64 = MeanField<Binary64, Binary64>;
using View64 = linalg::ConstMatrixView<Binary64>;
static_assert(std::is_constructible_v<Field64, const Factors64&, View64, Workspace<Binary64>&> &&
              !std::is_constructible_v<Field64, Factors64, View64, Workspace<Binary64>&> &&
              !std::is_constructible_v<Field64, const Factors64, View64, Workspace<Binary64>&>);

// Nothing public takes a preparation type narrower than the arrays, or another one.
template <class Real, class Work>
concept Accepted = requires(linalg::ConstMatrixView<Real> c) {
    typename MeanField<Real, Work>;
    orthonormality_defect<Work>(c);
    &closed_shell_fock<Real, Work>;
    &closed_shell_errors<Real, Work>;
    &closed_shell_rounding<Real, Work>;
    &closed_shell_sizes<Real, Work>;
    &solve_closed_shell<Real, Work>;
    typename ClosedShell<Real, Work>;
    typename ClosedShellSolution<Real, Work>;
};
template <class Real, class Work>
concept Refused = !requires { typename MeanField<Real, Work>; } &&
                  !requires { typename ClosedShell<Real, Work>; } &&
                  !requires { typename ClosedShellSolution<Real, Work>; } &&
                  !requires(linalg::ConstMatrixView<Real> c) { orthonormality_defect<Work>(c); } &&
                  !requires { &closed_shell_fock<Real, Work>; } &&
                  !requires { &closed_shell_errors<Real, Work>; } &&
                  !requires { &closed_shell_rounding<Real, Work>; } &&
                  !requires { &closed_shell_sizes<Real, Work>; } &&
                  !requires { &solve_closed_shell<Real, Work>; };
static_assert(Accepted<Binary32, Binary64> && Accepted<Binary64, Binary64>);
static_assert(Refused<Binary64, Binary32> && Refused<Binary32, Binary32>);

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
    using Matrix = linalg::Matrix<Real>;
    using Vector = linalg::Vector<Real>;
    using Factors = ProductFactors<Real, Work>;
    using View = linalg::ConstMatrixView<Real>;

    const ProductPlan<Real, Work>& plan() const {
        if (!plan_)
            throw std::runtime_error("Probe without a plan");
        return *plan_;
    }
    const Factors& factors() const {
        if (!factors_)
            throw std::runtime_error("Probe without factors");
        return *factors_;
    }

    static Vector read_vector() {
        const std::vector<Real> x = numbers<Real>();
        Vector result(static_cast<Index>(x.size()));
        for (std::size_t i = 0; i < x.size(); ++i)
            result(static_cast<Index>(i)) = x[i];
        return result;
    }
    static Matrix read_orbitals() { return read_matrix<Real>(); }

    void put_plan() const {
        const auto& p = plan();
        for (const auto& axis : p.axes())
            std::cout << ' ' << axis.size();
        for (const Index s : p.sets())
            std::cout << ' ' << s;
        std::cout << ' ' << p.groups().size() << ' ' << p.terms();
        for (const auto* x : {&p.sum().exponents, &p.sum().weights})
            for (const Real& v : *x)
                put(v);
        for (const auto& axis : p.axes())
            for (const Index x : axis.projection)
                std::cout << ' ' << x;
    }

    // The plan with a sum that no request gives, by the internal entry of G2.
    void give_sum() {
        const auto& p = plan();
        gausslet_product::detail::PlanParts<Real, Work> parts{p.charges(), p.positions(), p.axes(),
                                                              {},          p.accuracy(),  {}};
        parts.sum.exponents = numbers<Real>();
        parts.sum.weights = numbers<Real>();
        if (parts.sum.exponents.size() != parts.sum.weights.size() || parts.sum.weights.empty())
            throw std::runtime_error("Sum without a weight for each exponent");
        factors_.reset();
        plan_.emplace(gausslet_product::detail::Planner::complete(std::move(parts)));
    }

    // Every array of every distinct axis, with the declared errors of its elements.
    void declare() {
        const auto record = [](const Work& error) -> Quadrature<Work> {
            Quadrature<Work> result{};
            result.scale = Work(1);
            result.rounding = error;
            return result;
        };
        const auto one_body = [&](Index n, Index terms) -> gausslet::OneBody<Real, Work> {
            gausslet::OneBody<Real, Work> result{n, terms, numbers<Real>(), {}};
            for (const Work& error : numbers<Work>())
                result.records.push_back(record(error));
            return result;
        };
        std::vector<AxisFactors<Real, Work>> sets;
        std::vector<gausslet::PairFactors<Real, Work>> pairs;
        const Index last = *std::max_element(plan().sets().begin(), plan().sets().end());
        for (Index s = 0; s <= last; ++s) {
            AxisFactors<Real, Work>& set = sets.emplace_back();
            set.weights = numbers<Real>();
            const Index n = static_cast<Index>(set.weights.size());
            set.weight_record = record(number<Work>());
            set.sites.assign(set.weights.size(), {Real(0), Real(0)});
            set.overlap = one_body(n, 1);
            set.kinetic = one_body(n, 1);
            set.gaussian = one_body(n, plan().terms());
            auto& pair = pairs.emplace_back();
            pair.size = n;
            pair.exponents = plan().terms();
            pair.values = numbers<Real>();
            for (const Work& error : numbers<Work>())
                pair.records.emplace_back().sum = record(error);
        }
        factors_ = std::make_unique<const Factors>(plan(), line_, sets, pairs);
    }

    // The sites of the three axes. With arguments declared factors get them back.
    void sites() {
        if (std::cin.peek() == '\n') {
            std::cout << "sites";
            for (std::size_t i = 0; i < 3; ++i) {
                std::cout << ' ' << factors().axis(i).sites.size();
                for (const auto& site : factors().axis(i).sites)
                    put(site.value);
            }
            return;
        }
        std::vector<AxisFactors<Real, Work>> sets;
        std::vector<gausslet::PairFactors<Real, Work>> pairs;
        for (std::size_t i = 0; i < 3; ++i) {
            const std::vector<Real> x = numbers<Real>();
            if (plan().sets()[i] != static_cast<Index>(sets.size()))
                continue;
            sets.push_back(factors().axis(i));
            pairs.push_back(factors().pairs(i));
            for (std::size_t k = 0; k < x.size(); ++k)
                sets.back().sites.at(k).value = x[k];
        }
        factors_ = std::make_unique<const Factors>(plan(), line_, sets, pairs);
        std::cout << "sites";
    }

    // The declared factors again, without the interaction.
    void leave_one_body() {
        std::vector<AxisFactors<Real, Work>> sets;
        for (std::size_t i = 0; i < 3; ++i)
            if (plan().sets()[i] == static_cast<Index>(sets.size()))
                sets.push_back(factors().axis(i));
        factors_ = std::make_unique<const Factors>(plan(), line_, sets);
    }

    void put_arrays() const {
        const auto one = [](const auto& x) {
            std::cout << ' ' << x.records.size();
            for (const auto& record : x.records) {
                put(record.total());
                put(record.scale);
            }
            for (const Real& v : x.values)
                put(v);
        };
        Index next = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            if (plan().sets()[i] != next)
                continue;
            ++next;
            const auto& set = factors().axis(i);
            for (const Real& w : set.weights)
                put(w);
            put(set.weight_record.total());
            put(set.weight_record.scale);
            one(set.overlap);
            one(set.kinetic);
            one(set.gaussian);
            const auto& pairs = factors().pairs(i);
            std::cout << ' ' << pairs.records.size();
            for (const auto& record : pairs.records) {
                put(record.sum.total());
                put(record.sum.scale);
            }
            for (const Real& v : pairs.values)
                put(v);
        }
    }

    // A checksum of values, each converted once to binary64, zeros without their sign.
    static std::uint64_t checksum(const std::vector<Real>& values) {
        std::uint64_t result = 0xcbf29ce484222325U;
        for (const Real& v : values) {
            const auto x = math::convert<Binary64>(v);
            const std::uint64_t bits = x == 0 ? 0 : std::bit_cast<std::uint64_t>(x);
            result = (result ^ bits) * 0x100000001b3U;
        }
        return result;
    }

    // What the present factors were made with, from the objects themselves: the types, the
    // amplitudes of the line, the accuracy, the sum, the maps and sites of the axes, and for every
    // array of every distinct axis the record of its quadrature and a checksum of its values. The
    // overlaps are written in full, because the defect of the metric follows from them.
    void put_used() const {
        const auto& p = factors().plan();
        const auto& a = p.accuracy();
        const auto& taps = factors().line().expansion.taps;
        std::vector<Real> amplitudes;
        for (const Work& v : taps.values)
            amplitudes.push_back(math::convert<Real>(v));
        std::cout << "used " << scalar_traits<Real>::precision() << ' '
                  << scalar_traits<Work>::precision() << ' ' << taps.first << ' '
                  << checksum(amplitudes) << ' ' << a.bits << ' ' << a.more_sites << ' '
                  << a.more_nodes << ' ' << p.terms();
        for (const auto* x : {&p.sum().exponents, &p.sum().weights})
            for (const Real& v : *x)
                put(v);
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& axis = p.axes()[i];
            std::cout << ' ' << p.sets()[i] << ' ' << axis.sites.first << ' ' << axis.sites.last
                      << ' ' << axis.map.centers.size();
            for (const auto* x : {&axis.map.centers, &axis.map.cores})
                for (const Real& v : *x)
                    put(v);
            for (const Real& v : {axis.map.strength.value(), axis.map.spacing, axis.map.offset})
                put(v);
        }
        const auto one = [](const Quadrature<Work>& q) {
            std::cout << ' ' << q.nodes << ' ' << q.halo << ' ' << q.window << ' ' << q.halved;
            for (const Work& v : {q.step, q.scale, q.total()})
                put(v);
        };
        Index next = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            if (p.sets()[i] != next)
                continue;
            ++next;
            const auto& set = factors().axis(i);
            one(set.weight_record);
            std::cout << ' ' << checksum(set.weights);
            for (const auto* x : {&set.overlap, &set.kinetic, &set.gaussian}) {
                std::cout << ' ' << x->records.size();
                for (const auto& record : x->records)
                    one(record);
                std::cout << ' ' << checksum(x->values);
            }
            for (const Real& v : set.overlap.values)
                put(v);
            const auto& pairs = factors().pairs(i);
            std::cout << ' ' << pairs.records.size();
            for (const auto& record : pairs.records) {
                one(record.sum);
                put(record.sharp_step);
                std::cout << ' ' << record.uniform << ' ' << record.local;
            }
            std::cout << ' ' << checksum(pairs.values);
        }
    }

    // Rows of the interaction, each its action on a unit charge: how many elements are negative,
    // the smallest and the largest one.
    void put_signs() const {
        const Interaction<Real, Work> v(factors());
        Workspace<Real> workspace(plan());
        Vector unit(plan().sizes().functions), row(unit.size());
        const Index rows = count(1, 1 << 20);
        std::vector<Index> sites;
        for (Index k = 0; k < rows; ++k)
            sites.push_back(count(0, unit.size() - 1));
        Index negative = 0;
        std::optional<Real> least, most;
        for (const Index site : sites) {
            unit(site) = Real(1);
            v.apply(unit, row, workspace);
            unit(site) = Real(0);
            for (Index i = 0; i < row.size(); ++i) {
                negative += row(i) < 0 ? 1 : 0;
                least = least ? math::min(*least, row(i)) : row(i);
                most = most ? math::max(*most, row(i)) : row(i);
            }
        }
        std::cout << "signs " << rows << ' ' << rows * row.size() << ' ' << negative;
        put(*least);
        put(*most);
    }

    void put_fock(const Matrix& c) const {
        const ClosedShellFock<Real> fock = closed_shell_fock(factors(), c.view());
        const OccupiedResidual<Real> residual = occupied_residual<Real>(c.view(), fock);
        const auto& e = fock.energy;
        std::cout << "fock";
        for (const Real& x :
             {e.nuclear, e.one_electron, e.kinetic, e.coulomb, e.exchange, e.total()})
            put(x);
        put(fock.image);
        put(fock.epsilon);
        put(residual.vectors);
        put(residual.norm);
    }

    void put_field(const Matrix& c, const Matrix& x) const {
        Workspace<Real> workspace(plan());
        const MeanField<Real, Work> field(factors(), c.view(), workspace);
        Vector out(x.rows());
        std::cout << "field";
        for (Index k = 0; k < x.columns(); ++k) {
            field.coulomb(x.column(k), out, workspace);
            put(std::as_const(out).view());
            field.exchange(x.column(k), out, workspace);
            put(std::as_const(out).view());
        }
    }

    // The actions of G2 that the module is made of.
    void put_actions(const Matrix& x) const {
        Workspace<Real> workspace(plan());
        const OneBody<Real, Work> h(factors());
        const Interaction<Real, Work> v(factors());
        Vector out(x.rows());
        std::cout << "actions";
        for (Index k = 0; k < x.columns(); ++k) {
            h.apply(x.column(k), out, workspace);
            put(std::as_const(out).view());
            h.kinetic(x.column(k), out, workspace);
            put(std::as_const(out).view());
            v.apply(x.column(k), out, workspace);
            put(std::as_const(out).view());
        }
    }

    // Leading values of the weights, from which the caller chooses declared ones.
    void put_regular() const {
        std::cout << "regular";
        for (const auto& axis : plan().axes()) {
            const std::vector<Real> ones(static_cast<std::size_t>(axis.size()), Real(1));
            for (const Work& ratio : gausslet_product::detail::weight_ratios(line_, axis, ones))
                put(Work(1 / ratio));
        }
    }

    void put_errors(const Matrix& c) const {
        const ClosedShellFock<Real> fock = closed_shell_fock(factors(), c.view());
        const ClosedShellErrors<Work> e = closed_shell_errors(factors(), c.view(), fock);
        std::cout << "errors";
        for (const Work& x : {e.kinetic, e.attraction, e.metric, e.interaction, e.weights,
                              e.orthonormality, e.arrays(), orthonormality_defect<Work>(c.view())})
            put(x);
    }

    // The defect alone, without a Fock action that could refuse the orbitals first.
    static void put_defect(const Matrix& c) {
        const Work defect = orthonormality_defect<Work>(std::as_const(c).view());
        std::cout << "defect";
        put(defect);
    }

    static void put_products(const Real& start, const std::vector<Real>& x,
                             const std::vector<Real>& y) {
        gausslet_scf::detail::CompensatedSum<Real> sum(static_cast<Index>(x.size()), start);
        for (std::size_t i = 0; i < x.size(); ++i)
            sum.add(x[i], y.at(i));
        std::cout << "products";
        put(sum.value());
        put(sum.error());
    }

    // Refusals that must come before any allocation of the size of the basis. It writes the
    // error and the bytes of the largest allocation, -1 if they are not counted.
    void guard(const std::string& kind) const {
        const Index huge = Index(1) << 60, n = plan().sizes().functions;
        const View empty(nullptr, huge, 0, huge);
        const Matrix two(n, 2);
        const bool other = kind == "field-workspace";
        Workspace<Real> workspace(other ? previous_.value() : plan());
        const ClosedShellFock<Real> fock{{}, {}, {Real(0), Real(0), Real(0), Real(0), Real(0)}};
        std::string error = "none";
        begin_largest_allocation();
        try {
            if (kind == "field")
                MeanField<Real, Work>(factors(), empty, workspace);
            else if (other)
                MeanField<Real, Work>(factors(), two.view(), workspace);
            else if (kind == "fock")
                closed_shell_fock(factors(), empty);
            else if (kind == "residual")
                occupied_residual<Real>(empty, fock);
            else if (kind == "defect")
                orthonormality_defect<Work>(empty);
            else if (kind == "errors")
                closed_shell_errors(factors(), empty, fock);
            else if (kind == "rounding")
                closed_shell_rounding(factors(), empty);
            else if (kind == "nuclei-fock")
                closed_shell_fock(factors(), two.view());
            else if (kind == "nuclei-rounding")
                closed_shell_rounding(factors(), two.view());
            else
                throw std::runtime_error("Unknown guard " + kind);
        } catch (const Error& e) {
            error = std::string(to_string(e.kind())) + ' ' + e.what();
        }
        const Index bytes = largest_allocation().value_or(-1);
        std::cout << "guard " << bytes << ' ' << error;
    }

    void put_rounding(const Matrix& c) const {
        const ClosedShellRounding<Work> e = closed_shell_rounding(factors(), c.view());
        std::cout << "rounding";
        for (const auto& x : {e.energy, e.residual}) {
            std::cout << ' ' << x.has_value();
            if (x)
                put(*x);
        }
    }

    // Forbidden arguments. Good ones are one orbital, the first function.
    void misuse(const std::string& kind) const {
        const Index n = plan().sizes().functions;
        Workspace<Real> workspace(plan());
        Matrix c(n, 2);
        c(0, 0) = c(1, 1) = Real(1);
        const View one = std::as_const(c).block(0, 0, n, 1);
        Vector in(n + 1), out(n + 1);
        in(0) = Real(1);
        const linalg::ConstVectorView<Real> good(in.data(), n, 1);
        const linalg::VectorView<Real> result(out.data(), n, 1);
        const auto cut = kind.find('-');
        const std::string action = kind.substr(0, cut), fault = kind.substr(cut + 1);
        if (action == "coulomb" || action == "exchange") {
            const MeanField<Real, Work> field(factors(), one, workspace);
            const auto apply = [&](linalg::ConstVectorView<Real> x, linalg::VectorView<Real> y,
                                   Workspace<Real>& w) {
                if (action == "coulomb")
                    field.coulomb(x, y, w);
                else
                    field.exchange(x, y, w);
            };
            if (fault == "good")
                apply(good, result, workspace);
            else if (fault == "long")
                apply(in, result, workspace);
            else if (fault == "short")
                apply(good, linalg::VectorView<Real>(out.data(), n - 1, 1), workspace);
            else if (fault == "overlap")
                apply(good, linalg::VectorView<Real>(in.data() + 1, n, 1), workspace);
            else if (fault == "orbitals")
                apply(good, c.column(0), workspace);
            else if (fault == "neighbor") // allowed: another column of the same matrix
                apply(good, c.column(1), workspace);
            else if (fault == "input-orbital") // allowed: only read
                apply(one.column(0), result, workspace);
            else if (fault == "workspace")
                apply(good,
                      linalg::VectorView<Real>(gausslet_product::detail::Scratch::first(workspace),
                                               n, 1),
                      workspace);
            else if (fault == "infinite") {
                in(0) = -math::log(Real(0));
                apply(good, result, workspace);
            } else
                throw std::runtime_error("Unknown misuse " + kind);
        } else {
            const ClosedShellFock<Real> fock = closed_shell_fock(factors(), one);
            if (kind == "residual-orbitals")
                occupied_residual<Real>(c.view(), fock);
            else if (kind == "residual-length")
                occupied_residual<Real>(std::as_const(c).block(0, 0, n - 1, 1), fock);
            else if (kind == "errors-orbitals")
                closed_shell_errors(factors(), std::as_const(c).view(), fock);
            else
                throw std::runtime_error("Unknown misuse " + kind);
        }
        std::cout << "misuse";
    }

    void command(const std::string& name) {
        if (name == "plan") {
            factors_.reset();
            previous_.reset();
            if (plan_)
                previous_.emplace(*plan_);
            plan_.reset();
            auto input = read_system<Real>();
            for (auto& atom : input.geometry.atoms)
                for (Real& x : atom.position)
                    x = shifted(x, shift_);
            const auto request = read_request<Real>();
            input_ = input;
            molecule_ = system::make_molecule(input);
            plan_.emplace(gausslet_product::plan<Work>(*molecule_, request));
            std::cout << name;
            put_plan();
        } else if (name == "shift") { // powers of two for the positions of all later plans
            shift_ = count(-(Index(1) << 40), Index(1) << 40);
            std::cout << name;
        } else if (name == "sum") {
            give_sum();
            std::cout << name;
            put_plan();
        } else if (name == "one-body" || name == "prepare") {
            factors_ = std::make_unique<const Factors>(prepare_one_body(plan(), line_));
            if (name == "prepare")
                factors_ = std::make_unique<const Factors>(add_interaction(factors()));
            std::cout << name;
        } else if (name == "declare") {
            declare();
            std::cout << name;
        } else if (name == "one-body-only") {
            leave_one_body();
            std::cout << name;
        } else if (name == "used") {
            put_used();
        } else if (name == "signs") {
            put_signs();
        } else if (name == "arrays") {
            std::cout << name;
            put_arrays();
        } else if (name == "fock") {
            put_fock(read_orbitals());
        } else if (name == "field") {
            const Matrix c = read_orbitals();
            put_field(c, read_orbitals());
        } else if (name == "actions") {
            put_actions(read_orbitals());
        } else if (name == "regular") {
            put_regular();
        } else if (name == "errors") {
            put_errors(read_orbitals());
        } else if (name == "rounding") {
            put_rounding(read_orbitals());
        } else if (name == "roundings") { // counts for made-up sizes
            const Index action = count(), functions = count(), occupied = count();
            const Index roundings =
                gausslet_scf::detail::energy_roundings(action, functions, occupied);
            std::cout << name << ' ' << roundings << ' '
                      << gausslet_scf::detail::image_roundings(action, occupied);
        } else if (name == "nuclear") {
            const Index roundings = gausslet_scf::detail::nuclear_roundings(count());
            std::cout << name << ' ' << roundings;
        } else if (name == "countable") {
            const bool good = gausslet_scf::detail::countable<Real, Work>(count());
            std::cout << name << ' ' << good;
        } else if (name == "negligible") {
            const Work loss = number<Work>(), positive = number<Work>();
            const bool good =
                gausslet_scf::detail::underflow_negligible<Real, Work>(loss, positive);
            std::cout << name << ' ' << good;
        } else if (name == "loss") {
            const Index functions = count(), occupied = count();
            const Work most = number<Work>(), allowance = number<Work>();
            const Work loss =
                gausslet_scf::detail::underflow_loss(functions, occupied, most, allowance);
            std::cout << name;
            put(loss);
        } else if (name == "inflation") {
            const Work x = gausslet_scf::detail::charge_inflation<Real, Work>(count());
            std::cout << name;
            put(x);
        } else if (name == "terms") {
            gausslet_scf::detail::CompensatedSum<Real>::check(count());
            std::cout << name;
        } else if (name == "defect") {
            put_defect(read_orbitals());
        } else if (name == "products") {
            const Real start = number<Real>();
            const std::vector<Real> x = numbers<Real>();
            put_products(start, x, numbers<Real>());
        } else if (name == "guard") {
            guard(word());
        } else if (name == "misuse") {
            misuse(word());
        } else if (name == "again") { // the numbers of part A for orbitals of the solver
            const std::string which = word();
            const Matrix* c = solving_.find(which);
            std::cout << name << ' ';
            if (c != nullptr) {
                put_fock(*c);
                std::cout << " | ";
                put_errors(*c);
                std::cout << " | ";
                put_rounding(*c);
            }
        } else if (name == "sites") {
            sites();
        } else if (name == "molecule") { // for the solver only: charge, multiplicity, nuclei
            input_.charge = count();
            input_.multiplicity = count();
            if (word() == "exchanged")
                std::swap(input_.geometry.atoms.at(0), input_.geometry.atoms.at(1));
            molecule_ = system::make_molecule(input_);
            std::cout << name;
        } else if (name == "rebuild") { // the factors again from the exported data alone
            const auto data = gausslet_product::export_hamiltonian(
                molecule_.value(), factors(),
                gausslet_product::ExportRequest<Real>{{"W652"}, {}, {}});
            factors_ = std::make_unique<const Factors>(gausslet_product::rebuild_factors(data));
            std::cout << name;
        } else if (!solving_.command(name, factors_.get(), molecule_)) {
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    gausslet::Line<Work> line_;
    std::optional<ProductPlan<Real, Work>> plan_, previous_;
    std::unique_ptr<const Factors> factors_;
    Index shift_ = 0;
    io::SystemInput<Real> input_;
    std::optional<system::Molecule<Real>> molecule_;
    Solving<Real, Work> solving_;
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

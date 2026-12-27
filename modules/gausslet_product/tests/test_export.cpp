#include "allocations.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_product/hamiltonian.hpp"
#include "request.hpp"

#include <cstdint>
#include <memory>
#include <sstream>
#include <string_view>

// Probe of the exported data. `make` reads a line and a request and prints the original
// objects, the data and what the originals give. `read` is another process without a line, a
// plan or factors: it gets the printed data only and prints what the rebuilt factors give.
// tools/symbolic/export_gausslet.py owns every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_product;
using gausslet::Quadrature;
using gausslet::Stored;
using gausslet::probe::count;
using gausslet::probe::word;

// Numbers with the sign of a zero, which the form of the other probes does not have.
template <RealScalar Real> std::string spelled(const Real& x) {
    if (!math::is_finite(x))
        return x == x ? (x > 0 ? "inf" : "-inf") : "nan";
    if (x == 0)
        return Real(1) / x < 0 ? "-0p0" : "0p0";
    return text(gausslet::exact_dyadic(x));
}
template <RealScalar Real> Real parsed(const std::string& s) {
    const Real infinity = -math::log(Real(0));
    if (s == "inf")
        return infinity;
    if (s == "-inf")
        return -infinity;
    if (s == "nan")
        return infinity - infinity;
    // Not parse_dyadic(): its exponents end above those of the smallest numbers of MPFR.
    gausslet::Dyadic y;
    y.negative = s[0] == '-';
    const std::size_t end = s.find('p'), first = y.negative ? 1 : 0;
    y.bits = s.substr(first, end - first);
    if (end == std::string::npos || y.bits.empty() ||
        y.bits.find_first_not_of("01") != std::string::npos)
        throw std::runtime_error("Malformed number of the probe");
    y.exponent = std::stol(s.substr(end + 1));
    const Stored<Real> x = gausslet::store<Real>(y);
    if (x.error != 0)
        throw std::runtime_error("Probe input is not exact");
    return x.value == 0 && s[0] == '-' ? Real(-x.value) : x.value;
}

// One line for each member: its name, the number of its words, and the words.
class Writer {
  public:
    void begin(const std::string& name) { name_ = name; }
    void end() {
        std::cout << name_ << ' ' << words_.size();
        for (const std::string& w : words_)
            std::cout << ' ' << w;
        std::cout << '\n';
        words_.clear();
    }
    void size(std::size_t&) {}
    template <RealScalar Real> void item(Real& x) { words_.push_back(spelled(x)); }
    void item(Index& x) { words_.push_back(std::to_string(x)); }
    void item(int& x) { words_.push_back(std::to_string(x)); }
    void item(bool& x) { words_.push_back(x ? "1" : "0"); }
    void token(std::string& x) { words_.push_back(x.empty() ? "_" : x); }
    void item(std::string& x) { // several words
        std::istringstream in(x);
        for (std::string w; in >> w;)
            words_.push_back(w);
    }

  private:
    std::string name_;
    std::vector<std::string> words_;
};

class Reader {
  public:
    void begin(const std::string& name) {
        if (const std::string found = word(); found != name)
            throw std::runtime_error("Expected " + name + ", found " + found);
        words_.resize(static_cast<std::size_t>(count(0, 1 << 24)));
        for (std::string& w : words_)
            w = word();
        next_ = 0;
    }
    void end() const {
        if (next_ != words_.size())
            throw std::runtime_error("Words left in a member");
    }
    // The words that are left.
    void size(std::size_t& n) const { n = words_.size() - next_; }
    template <RealScalar Real> void item(Real& x) { x = parsed<Real>(take()); }
    void item(Index& x) { x = std::stol(take()); }
    void item(int& x) { x = std::stoi(take()); }
    void item(bool& x) { x = take() == "1"; }
    void token(std::string& x) {
        x = take();
        if (x == "_")
            x.clear();
    }
    void item(std::string& x) {
        x.clear();
        while (next_ < words_.size())
            x += (x.empty() ? "" : " ") + take();
    }

  private:
    const std::string& take() {
        if (next_ == words_.size())
            throw std::runtime_error("Word missing in a member");
        return words_[next_++];
    }
    std::vector<std::string> words_;
    std::size_t next_ = 0;
};

template <class Archive, class... Items>
void member(Archive& a, const std::string& name, Items&... items) {
    a.begin(name);
    (a.item(items), ...);
    a.end();
}

template <class Archive, class Item>
void list(Archive& a, const std::string& name, std::vector<Item>& items) {
    a.begin(name);
    std::size_t n = items.size();
    a.size(n);
    items.resize(n);
    for (Item& x : items)
        a.item(x);
    a.end();
}

template <class Archive, class Item, std::size_t N>
void rows(Archive& a, const std::string& name, std::vector<std::array<Item, N>>& items) {
    a.begin(name);
    std::size_t n = items.size() * N;
    a.size(n);
    items.resize(n / N);
    for (auto& row : items)
        for (Item& x : row)
            a.item(x);
    a.end();
}

// Lists of numbers with the length of each in front.
template <class Archive>
void lists(Archive& a, const std::string& name, std::vector<std::vector<Index>>& items) {
    a.begin(name);
    Index n = gausslet::detail::size(items.size());
    a.item(n);
    items.resize(static_cast<std::size_t>(n));
    for (auto& x : items) {
        Index m = gausslet::detail::size(x.size());
        a.item(m);
        x.resize(static_cast<std::size_t>(m));
        for (Index& i : x)
            a.item(i);
    }
    a.end();
}

// Zero or one word that tells whether something is there.
template <class Archive, class Item>
void presence(Archive& a, const std::string& name, std::optional<Item>& x) {
    bool there = x.has_value();
    member(a, name, there);
    if (there && !x.has_value())
        x.emplace();
}

template <class Archive, RealScalar Work> void items(Archive& a, Quadrature<Work>& q) {
    a.item(q.step);
    for (Index* x : {&q.nodes, &q.halo, &q.window})
        a.item(*x);
    a.item(q.halved);
    for (Work* x : {&q.largest, &q.scale, &q.alternation, &q.refinement, &q.omitted, &q.enlargement,
                    &q.amplitude, &q.position, &q.rounding})
        a.item(*x);
}
constexpr std::size_t quadrature_words = 14, pair_words = quadrature_words + 14;

template <class Archive, RealScalar Work>
void records(Archive& a, const std::string& name, std::vector<Quadrature<Work>>& all) {
    a.begin(name);
    std::size_t n = all.size() * quadrature_words;
    a.size(n);
    all.resize(n / quadrature_words);
    for (auto& q : all)
        items(a, q);
    a.end();
}

template <class Archive, RealScalar Work>
void records(Archive& a, const std::string& name, std::vector<gausslet::PairRecord<Work>>& all) {
    a.begin(name);
    std::size_t n = all.size() * pair_words;
    a.size(n);
    all.resize(n / pair_words);
    for (auto& r : all) {
        items(a, r.sum);
        for (Work* x :
             {&r.sharp_step, &r.inner_alternation, &r.outer_alternation, &r.inner_refinement,
              &r.outer_refinement, &r.comparison, &r.asymmetry, &r.before})
            a.item(*x);
        for (Index* x : {&r.uniform, &r.local, &r.compared, &r.unresolved, &r.row, &r.column})
            a.item(*x);
    }
    a.end();
}

template <class Archive, class Part> void array(Archive& a, const std::string& name, Part& x) {
    member(a, name + ".shape", x.size, x.exponents);
    list(a, name + ".values", x.values);
    records(a, name + ".records", x.records);
}

template <class Archive, RealScalar Work> void line_members(Archive& a, gausslet::Line<Work>& x) {
    member(a, "line.spacing", x.spacing.value, x.spacing.error);
    member(a, "line.width", x.expansion.width.numerator, x.expansion.width.denominator);
    member(a, "line.stages", x.expansion.stages);
    member(a, "line.first", x.expansion.taps.first);
    list(a, "line.taps", x.expansion.taps.values);
    list(a, "line.storage", x.expansion.storage);
    member(a, "line.preparation", x.expansion.preparation);
    list(a, "line.weighted", x.weighted);
    member(a, "line.fine.width", x.fine.width.numerator, x.fine.width.denominator);
    list(a, "line.fine.values", x.fine.values);
    list(a, "line.fine.radii", x.fine.radii);
    member(a, "line.fine.tail", x.fine.tail);
    list(a, "line.metric.values", x.metric.values);
    list(a, "line.metric.radii", x.metric.radii);
    member(a, "line.metric.bounds", x.metric.arithmetic, x.metric.omitted, x.metric.transfer,
           x.metric.defect);
    member(a, "line.budgets", x.budgets.point[0], x.budgets.point[1], x.budgets.point[2],
           x.budgets.area, x.budgets.moment, x.budgets.metric);
    member(a, "line.domain", x.domain.sites, x.domain.extent);
}

template <class Archive, RealScalar Real>
void map_members(Archive& a, const std::string& name, gausslet::MapSpec<Real>& x,
                 SiteLabels& sites) {
    list(a, name + ".centers", x.centers);
    list(a, name + ".cores", x.cores);
    presence(a, name + ".has_strength", x.strength);
    if (x.strength.has_value())
        member(a, name + ".strength", *x.strength);
    member(a, name + ".spacing", x.spacing);
    member(a, name + ".offset", x.offset);
    member(a, name + ".sites", sites.first, sites.last);
}

template <class Archive, RealScalar Real, RealScalar Work>
void set_members(Archive& a, const std::string& name, AxisFactors<Real, Work>& x) {
    a.begin(name + ".positions");
    std::size_t n = 2 * x.sites.size();
    a.size(n);
    x.sites.resize(n / 2);
    for (auto& site : x.sites) {
        a.item(site.value);
        a.item(site.error);
    }
    a.end();
    list(a, name + ".weights", x.weights);
    a.begin(name + ".weight_record");
    items(a, x.weight_record);
    a.end();
    array(a, name + ".overlap", x.overlap);
    array(a, name + ".kinetic", x.kinetic);
    array(a, name + ".gaussian", x.gaussian);
}

template <class Archive, RealScalar Real>
void sum_members(Archive& a, std::optional<gausslet::SumRequest<Real>>& request,
                 gausslet::GaussianSum<Real>& x) {
    presence(a, "sum.has_request", request);
    if (request.has_value())
        member(a, "sum.request", request->tolerance, request->range, request->last_node);
    list(a, "sum.exponents", x.exponents);
    list(a, "sum.weights", x.weights);
    member(a, "sum.step", x.step);
    member(a, "sum.nodes", x.first, x.last);
    member(a, "sum.node", x.node);
    member(a, "sum.bounds", x.alias, x.merged, x.rounding, x.evaluation);
}

// The whole of the data, in one place for both directions.
template <class Archive, RealScalar Real, RealScalar Work>
void members(Archive& a, HamiltonianData<Real, Work>& d) {
    list(a, "system.charges", d.system.charges);
    rows(a, "system.positions", d.system.positions);
    member(a, "system.charge", d.system.charge);
    member(a, "system.electrons", d.system.electrons.total, d.system.electrons.alpha,
           d.system.electrons.beta);
    member(a, "system.repulsion", d.system.repulsion);
    a.begin("line.bank");
    std::size_t stages = d.line.bank.size();
    a.size(stages);
    d.line.bank.resize(stages);
    for (std::string& name : d.line.bank)
        a.token(name);
    a.end();
    line_members(a, d.line.line);
    for (std::size_t i = 0; i < 3; ++i) {
        const std::string name = "axis" + std::to_string(i);
        map_members(a, name, d.axes[i].map, d.axes[i].sites);
        list(a, name + ".projections", d.axes[i].projections);
        lists(a, name + ".nuclei", d.axes[i].nuclei);
        member(a, name + ".set", d.axes[i].set);
    }
    Index sets = gausslet::detail::size(d.sets.size());
    member(a, "sets", sets);
    d.sets.resize(static_cast<std::size_t>(sets));
    for (std::size_t k = 0; k < d.sets.size(); ++k)
        set_members(a, "set" + std::to_string(k), d.sets[k]);
    member(a, "metric", d.metric);
    sum_members(a, d.sum.request, d.sum.terms);
    member(a, "one_body.charged_axis", d.one_body.charged_axis);
    lists(a, "one_body.groups", d.one_body.groups);
    Index status = static_cast<Index>(d.status);
    member(a, "interaction.status", status);
    d.status = static_cast<InteractionStatus>(status);
    member(a, "interaction.reason", d.reason);
    presence(a, "interaction.present", d.interaction);
    if (d.interaction.has_value()) {
        member(a, "interaction.rule", d.interaction->rule);
        auto& pairs = d.interaction->pairs;
        Index n = gausslet::detail::size(pairs.size());
        member(a, "interaction.sets", n);
        pairs.resize(static_cast<std::size_t>(n));
        for (std::size_t k = 0; k < pairs.size(); ++k)
            array(a, "pair" + std::to_string(k), pairs[k]);
    }
    auto& c = d.conventions;
    member(a, "conventions.order", c.order);
    member(a, "conventions.two_electron", c.two_electron);
    member(a, "conventions.energy", c.energy);
    member(a, "conventions.length", c.length);
    member(a, "conventions.array_type", c.array_type);
    member(a, "conventions.record_type", c.record_type);
    member(a, "conventions.precisions", c.array_precision, c.record_precision);
    auto& e = d.errors;
    member(a, "errors.kinetic", e.one_body.kinetic);
    member(a, "errors.metric", e.one_body.metric);
    member(a, "errors.attraction", e.one_body.attraction);
    presence(a, "errors.has_sum", e.sum);
    if (e.sum.has_value())
        member(a, "errors.sum", e.sum->alias, e.sum->merged, e.sum->contact, e.sum->lowest,
               e.sum->rounding);
    presence(a, "errors.has_interaction", e.interaction);
    if (e.interaction.has_value()) {
        InteractionNorms<Work>& x = *e.interaction;
        member(a, "errors.weights", x.weights[0], x.weights[1], x.weights[2]);
        rows(a, "errors.p", x.p);
        rows(a, "errors.error", x.error);
    }
    presence(a, "dense.has_one_body", d.dense.one_body);
    if (d.dense.one_body.has_value())
        list(a, "dense.one_body", *d.dense.one_body);
    presence(a, "dense.has_interaction", d.dense.interaction);
    if (d.dense.interaction.has_value())
        list(a, "dense.interaction", *d.dense.interaction);
}

// The original objects by their own accessors, with the names of the members.
template <RealScalar Real, RealScalar Work>
void sources(const ProductFactors<Real, Work>& factors) {
    Writer a;
    const auto& plan = factors.plan();
    auto line = factors.line();
    line_members(a, line);
    for (std::size_t i = 0; i < 3; ++i) {
        const std::string name = "axis" + std::to_string(i);
        auto axis = plan.axes()[i];
        map_members(a, name, axis.map, axis.sites);
        list(a, name + ".projections", axis.projections);
        list(a, name + ".projection", axis.projection);
        Index set = plan.sets()[i];
        member(a, name + ".set", set);
        auto arrays = factors.axis(i);
        set_members(a, "set" + std::to_string(set), arrays);
        if (factors.has_interaction()) {
            auto pairs = factors.pairs(i);
            array(a, "pair" + std::to_string(set), pairs);
        }
    }
    auto request = plan.sum_request();
    auto sum = plan.sum();
    sum_members(a, request, sum);
    Index charged = static_cast<Index>(plan.charged_axis());
    member(a, "one_body.charged_axis", charged);
    auto groups = plan.groups();
    lists(a, "one_body.groups", groups);
    std::cout << "end 0" << std::endl;
}

template <RealScalar Real> void show(const std::string& name, linalg::ConstVectorView<Real> x) {
    std::cout << name << ' ' << x.size();
    for (Index i = 0; i < x.size(); ++i)
        std::cout << ' ' << spelled(x(i));
    std::cout << '\n';
}
template <RealScalar Real> void show(const std::string& name, const linalg::Matrix<Real>& x) {
    show<Real>(name, linalg::ConstVectorView<Real>(x.view().data(), x.rows() * x.columns(), 1));
}
template <RealScalar Real> void show(const std::string& name, const std::vector<Real>& x) {
    show<Real>(name, linalg::ConstVectorView<Real>(x.data(), static_cast<Index>(x.size()), 1));
}

// All that can be formed from factors, in the same words for both kinds.
template <RealScalar Real, RealScalar Work>
void results(const ProductFactors<Real, Work>& factors) {
    const auto& plan = factors.plan();
    const auto& s = plan.sizes();
    const Index n = s.functions;
    linalg::Vector<Real> u(n), v(n), out(n);
    for (Index i = 0; i < n; ++i) {
        u(i) = math::from_integer<Real>((37 * i + 11) % 64 - 31) / 64;
        v(i) = math::from_integer<Real>((23 * i + 5) % 64 + 1) / 32;
    }
    const auto in = std::as_const(u).view(), other = std::as_const(v).view();
    Workspace<Real> workspace(plan);
    std::cout << "sizes 9";
    for (const Index x :
         {s.functions, s.factor_bytes, s.grouped_bytes, s.workspace_bytes, s.dense_bytes,
          s.operations, s.pair_bytes, s.interaction_operations, one_body_roundings(plan)})
        std::cout << ' ' << x;
    std::cout << '\n';
    // What the plan has besides the arrays and the parameters of the maps.
    std::vector<Real> numbers;
    for (std::size_t a = 0; a < plan.charges().size(); ++a) {
        numbers.push_back(factors.charge(static_cast<Index>(a)));
        for (const Real& x : plan.positions()[a])
            numbers.push_back(x);
    }
    if (const auto& r = plan.sum_request(); r.has_value())
        for (const Real& x : {r->tolerance, r->range, r->last_node})
            numbers.push_back(x);
    for (const Real& x : {plan.sum().step, plan.sum().node, plan.sum().alias, plan.sum().merged})
        numbers.push_back(x);
    show("plan", numbers);
    const OneBody<Real, Work> h(factors);
    show("input", in);
    h.apply(in, out, workspace);
    show("one_body", std::as_const(out).view());
    h.kinetic(in, out, workspace);
    show("kinetic", std::as_const(out).view());
    const linalg::Vector<Work> bound = one_body_rounding(factors, in, workspace);
    show("one_body_rounding", bound.view());
    const auto e = one_body_errors(factors);
    show("one_body_errors",
         std::vector<Work>{e.kinetic, e.metric, e.attraction, e.form(Work(3) / 2)});
    const Index limit = s.dense_bytes;
    show("one_body_matrix", one_body_matrix(factors, limit));
    show("attraction_matrix", attraction_matrix(factors, limit));
    KineticInverse<Real, Work>(factors).apply(Real(3) / 4, in, out, workspace);
    show("inverse", std::as_const(out).view());
    if (factors.has_interaction()) {
        const Interaction<Real, Work> interaction(factors);
        interaction.apply(in, out, workspace);
        show("interaction", std::as_const(out).view());
        const linalg::Vector<Work> limits = interaction_rounding(factors, in, workspace);
        show("interaction_rounding", limits.view());
        const auto f = interaction_errors(factors, in, other);
        show("interaction_errors", std::vector<Work>{f.weights, f.interaction});
        show("interaction_matrix", interaction_matrix(factors, limit));
    } else {
        try {
            Interaction<Real, Work> interaction(factors);
            std::cout << "interaction 0\n";
        } catch (const Error& x) {
            std::cout << "refused 1 " << to_string(x.kind()) << '\n';
        }
    }
    std::cout << "end 0" << std::endl;
}

// Numbers of moderate size with all bits, another one each time.
template <RealScalar Real> class Numbers {
  public:
    explicit Numbers(Index seed) : state_(static_cast<std::uint64_t>(seed) * 2 + 1) {}
    Real operator()() { // between 1/2 and 1
        Real x(0);
        for (long k = 0; k < scalar_traits<Real>::precision() + 16; k += 16) {
            state_ = state_ * 6364136223846793005U + 1442695040888963407U;
            x = Real((x + math::from_integer<Real>(static_cast<Index>(state_ >> 48))) / 65536);
        }
        return Real(x + 1) / 2 < 1 ? Real(Real(x + 1) / 2) : Real(Real(3) / 4);
    }

  private:
    std::uint64_t state_;
};

template <RealScalar Real, RealScalar Work> class Maker {
    using Data = HamiltonianData<Real, Work>;
    using Factors = ProductFactors<Real, Work>;
    using Sets = std::vector<AxisFactors<Real, Work>>;
    using Pairs = std::vector<gausslet::PairFactors<Real, Work>>;

  public:
    explicit Maker(gausslet::Line<Work> line) : line_(std::move(line)) {}

    void run() {
        for (std::string name; std::cin >> name;) {
            try {
                command(name);
            } catch (const Error& e) {
                std::cout << "error 0 " << to_string(e.kind()) << ' ' << e.what() << std::endl;
            }
        }
    }

  private:
    void command(const std::string& name) {
        if (name == "plan" || name == "signed-plan") {
            const Index charge = count(), multiplicity = count();
            auto input = testing::read_system<Real>();
            input.charge = charge;
            input.multiplicity = multiplicity;
            if (name != "plan") // every zero of the first nucleus gets a sign, which no text has
                for (Real& x : input.geometry.atoms.at(0).position)
                    if (x == 0)
                        x = -x;
            const auto request = testing::read_request<Real>();
            molecule_.reset(new system::Molecule<Real>(system::make_molecule(input)));
            factors_.reset();
            plan_.reset(
                new ProductPlan<Real, Work>(gausslet_product::plan<Work>(the_molecule(), request)));
        } else if (name == "prepare") {
            keep(prepare_one_body(the_plan(), line_));
        } else if (name == "interact") { // a refusal is kept for the export
            refusal_.clear();
            try {
                keep(add_interaction(the_factors()));
            } catch (const Error& e) {
                refusal_ = e.what();
            }
        } else if (name == "declare") {
            const Index seed = count(); // in the order of the input
            declare(seed, count(0, 1) == 1);
        } else if (name == "spoil") { // the weight of the first site of the last axis
            Sets all = sets();
            all.back().weights[0] = Real(0);
            auto& record = all.back().weight_record;
            record.largest = Work(0);
            for (const Real& w : all.back().weights)
                record.largest = math::max(record.largest, math::convert<Work>(w));
            record.scale = record.largest;
            keep(Factors(the_plan(), line_, all));
        } else if (name == "sources") {
            sources(the_factors());
            return;
        } else if (name == "export") {
            const bool dense = count(0, 1) == 1;
            Data data = exported(dense);
            Writer a;
            members(a, data);
            std::cout << "end 0" << std::endl;
            return;
        } else if (name == "results") {
            results(the_factors());
            return;
        } else if (name == "misuse") {
            misuse(word());
        } else if (name == "kept") {
            kept();
            return;
        } else {
            throw std::runtime_error("Unknown probe command " + name);
        }
        std::cout << name << " 0" << std::endl;
    }

    // A refused command leaves nothing for the next one.
    template <class Holder> static const typename Holder::element_type& held(const Holder& x) {
        if (!x)
            throw Error(ErrorKind::invalid_input, "Probe without a plan or factors");
        return *x;
    }
    const Factors& the_factors() const { return held(factors_); }
    const ProductPlan<Real, Work>& the_plan() const { return held(plan_); }
    const system::Molecule<Real>& the_molecule() const { return held(molecule_); }

    void keep(Factors factors) { factors_ = std::make_unique<const Factors>(factors); }

    ExportRequest<Real> request(bool dense) const {
        ExportRequest<Real> result{
            std::vector<std::string>(static_cast<std::size_t>(line_.expansion.stages), "W652"),
            refusal_,
            {}};
        if (dense)
            result.dense_limit = the_plan().sizes().dense_bytes;
        return result;
    }
    Data exported(bool dense) const {
        return export_hamiltonian(the_molecule(), the_factors(), request(dense));
    }

    Sets sets() const {
        Sets result;
        for (std::size_t i = 0; i < 3; ++i)
            if (the_plan().sets()[i] == static_cast<Index>(result.size()))
                result.push_back(the_factors().axis(i));
        return result;
    }

    // Arrays without any integral. All numbers differ that are not bound to others; the rest
    // is as the integrals of G1 leave it, because the rebuild compares them: grid, counts,
    // windows, parts that are zero, largest elements, sums and maxima. Beyond 48 bits the steps
    // are not those of the line: they only obey the bounds that the rebuild tests. The weights
    // are close to the regular ones.
    void declare(Index seed, bool interaction) {
        Numbers<Real> value(seed);
        Numbers<Work> error(seed + 1000);
        const Index terms = the_plan().terms(), bits = the_plan().accuracy().bits;
        const Index steps = bits <= 16 ? 8 : bits <= 48 ? 12 : 24;
        const Work first = steps == 8    ? Work(Work(1) / 2)
                           : steps == 12 ? Work(Work(35) / 100)
                                         : Work(Work(3 + error()) / 24);
        const Work part = gausslet::detail::scale(Work(1), bits <= 48 ? -20 : -52);
        const auto least = [&]() -> Work { return error() * part; };
        const auto record = [&](Quadrature<Work>& q, const std::vector<Real>& values, Index from,
                                Index count, Index n, Index halo, bool sharp) {
            q.window = sharp ? 9 + ++number_ % 90 : 0; // beyond v = 1
            q.halo = sharp ? 0 : halo;
            const Index parts = q.halved ? 2 : 1;
            q.nodes = sharp ? 2 * parts * q.window + 1 : parts * steps * (n - 1 + 2 * halo) + 1;
            q.step = sharp ? Work(first / math::from_integer<Work>(parts))
                           : Work(Work(1) / math::from_integer<Work>(parts * steps));
            q.largest = Work(0);
            for (Index k = from; k < from + count; ++k)
                q.largest = math::max(
                    q.largest,
                    math::convert<Work>(Real(math::abs(values[static_cast<std::size_t>(k)]))));
            if (scalar_traits<Real>::name != scalar_traits<Work>::name) // rounds to the element
                q.largest *= 1 + gausslet::detail::scale(error(), -30);
            q.scale = q.largest;
            for (Work* x : {&q.alternation, &q.refinement, &q.omitted, &q.enlargement, &q.amplitude,
                            &q.position, &q.rounding})
                *x = least();
        };
        const auto fill = [&](std::vector<Real>& values, Index n, Index matrices, bool identity,
                              const Real& more) {
            values.resize(static_cast<std::size_t>(matrices * n * n));
            for (Index m = 0; m < matrices; ++m)
                for (Index k = 0; k < n; ++k)
                    for (Index i = 0; i <= k; ++i) {
                        Real x = i == k ? Real(value() + more) : Real(value() / 8);
                        if (identity)
                            x = Real((i == k ? 1 : 0) + value() * math::convert<Real>(part));
                        values[static_cast<std::size_t>(m * n * n + i + n * k)] = x;
                        values[static_cast<std::size_t>(m * n * n + k + n * i)] = x;
                    }
        };
        Sets all;
        Pairs pairs;
        for (std::size_t i = 0; i < 3; ++i) {
            if (the_plan().sets()[i] != static_cast<Index>(all.size()))
                continue;
            const auto& axis = the_plan().axes()[i];
            const Index n = axis.size(), halo = 9 + 2 * static_cast<Index>(i);
            auto& set = all.emplace_back();
            const gausslet::CoordinateMap<Real, Work> map(axis.map);
            const Work area = gausslet::integral(line_, 0).value;
            for (Index j = axis.sites.first; j <= axis.sites.last; ++j) {
                const auto site = map.position(math::from_integer<Work>(j));
                set.sites.push_back({site.value, Real(site.radius * Real(1 + value() / 4))});
                const Work regular = area / math::sqrt(map.density(site.unrounded).value);
                set.weights.push_back(math::convert<Real>(Work(regular * Work(1 + error() / 16))));
            }
            set.weight_record.halved = ++number_ % 2 == 0;
            record(set.weight_record, set.weights, 0, n, n, halo, false);
            const auto one = [&](gausslet::OneBody<Real, Work>& x, Index exponents, Index centers,
                                 bool identity, const Real& more) {
                x.size = n;
                x.exponents = exponents;
                fill(x.values, n, exponents * centers, identity, more);
                x.records.resize(static_cast<std::size_t>(exponents * centers));
                const Index turn = ++number_ % 2;
                for (Index k = 0; k < exponents * centers; ++k) {
                    auto& r = x.records[static_cast<std::size_t>(k)];
                    r.halved = (k / exponents + turn) % 2 == 1;
                    record(r, x.values, k * n * n, n * n, n, halo, 2 * (k % exponents) > exponents);
                }
            };
            one(set.overlap, 1, 1, true, Real(0));
            one(set.kinetic, 1, 1, false, Real(3));
            one(set.gaussian, terms, static_cast<Index>(axis.projections.size()), false, Real(0));
            for (auto* x : {&set.overlap, &set.kinetic, &set.gaussian})
                for (auto& q : x->records)
                    if (q.window == 0)
                        q.enlargement = Work(0);
            set.overlap.records[0].position = set.kinetic.records[0].position = Work(0);
            auto& pair = pairs.emplace_back();
            pair.size = n;
            pair.exponents = terms;
            fill(pair.values, n, terms, false, Real(0));
            pair.records.resize(static_cast<std::size_t>(terms));
            for (Index k = 0; k < terms; ++k) {
                auto& r = pair.records[static_cast<std::size_t>(k)];
                auto& q = r.sum;
                q.halved = ++number_ % 2 == 0;
                record(q, pair.values, k * n * n, n * n, n, halo, false);
                r.sharp_step = q.halved ? Work(first / 2) : first;
                for (Work* x : {&r.inner_alternation, &r.outer_alternation, &r.inner_refinement,
                                &r.outer_refinement, &r.comparison, &r.asymmetry})
                    *x = least();
                q.alternation = math::max(r.inner_alternation, r.outer_alternation);
                q.refinement =
                    math::max(math::max(r.inner_refinement, r.outer_refinement), r.comparison);
                r.before = q.stepping() + math::max(q.omitted, q.enlargement) + least();
                r.local = 5 + 8 * k + ++number_ % 8; // more for each sharper Gaussian
                r.uniform = q.nodes - r.local;
                r.compared = 1 + ++number_ % 40;
                r.unresolved = ++number_ % 60;
                q.window = 9 + ++number_ % 70;
                r.column = number_ % n;
                r.row = (number_ / 4) % (r.column + 1);
            }
        }
        if (interaction)
            keep(Factors(the_plan(), line_, all, pairs));
        else
            keep(Factors(the_plan(), line_, all));
        refusal_.clear();
    }

    void misuse(const std::string& kind) const {
        ExportRequest<Real> r = request(false);
        if (kind == "no-bank")
            r.bank.pop_back();
        else if (kind == "more-banks")
            r.bank.push_back("W652");
        else if (kind == "empty-bank")
            r.bank[0].clear();
        else if (kind == "refusal")
            r.refusal = "Refused";
        else if (kind == "dense")
            r.dense_limit = the_plan().sizes().dense_bytes - 1;
        else if (kind == "contradiction") { // a record that no integral of G1 has
            Sets all = sets();
            all[0].kinetic.records[0].largest *= 2;
            export_hamiltonian(the_molecule(), Factors(the_plan(), line_, all), r);
        } else if (kind == "rebuilt" || kind == "added") {
            const Factors again = rebuild_factors(exported(false));
            if (kind == "added")
                add_interaction(again);
            else
                export_hamiltonian(the_molecule(), again, r);
        } else if (kind == "molecule" || kind == "charges" || kind == "less") {
            io::SystemInput<Real> input;
            for (std::size_t a = 0; a < the_plan().charges().size(); ++a) {
                io::Atom<Real> atom;
                atom.element = std::string(system::element_symbol(
                    static_cast<int>(the_plan().charges()[a]) + (kind == "charges" ? 2 : 0)));
                atom.position = the_plan().positions()[a];
                input.geometry.atoms.push_back(atom);
            }
            if (kind == "molecule")
                input.geometry.atoms.back().position[2] += Real(1) / 1024;
            else if (kind == "less") {
                input.geometry.atoms.pop_back();
                input.multiplicity = 2;
            }
            export_hamiltonian(system::make_molecule(input), the_factors(), r);
        } else
            throw std::runtime_error("Unknown misuse " + kind);
        export_hamiltonian(the_molecule(), the_factors(), r);
    }

    static std::string whole(Data data) {
        std::ostringstream text;
        std::streambuf* old = std::cout.rdbuf(text.rdbuf());
        Writer a;
        members(a, data);
        std::cout.rdbuf(old);
        return text.str();
    }

    // The data after every source is gone or overwritten; copies, moves and assignments;
    // rebuilt factors after the data are gone.
    void kept() {
        ExportRequest<Real> r = request(true);
        auto plan = std::make_unique<ProductPlan<Real, Work>>(the_plan());
        auto factors = std::make_unique<Factors>(the_factors());
        auto molecule = std::make_unique<system::Molecule<Real>>(the_molecule());
        std::unique_ptr<Data> data;
        data.reset(new Data(export_hamiltonian(*molecule, *factors, r)));
        const std::string first = whole(*data);
        std::vector<bool> same;
        factors.reset();
        plan.reset();
        molecule.reset();
        for (std::string& name : r.bank)
            name = "none";
        r.refusal = "other";
        same.push_back(whole(*data) == first);
        Data copy(*data);
        Data moved(std::move(*data)); // the source stays as good as before
        same.push_back(whole(copy) == first);
        same.push_back(whole(moved) == first);
        same.push_back(whole(*data) == first);
        const Factors rebuilt = rebuild_factors(*data);
        Data other(*data);
        other.system.charges.clear();
        other.sets.clear();
        other.reason = "other";
        same.push_back(whole(*data) == first);
        other = *data;
        same.push_back(whole(other) == first);
        Data empty;
        empty = *data;
        same.push_back(whole(empty) == first);
        Data& self = other;
        other = self;
        same.push_back(whole(other) == first);
        // A number of every array is overwritten, then the data are destroyed.
        const std::string before = result(rebuilt);
        for (auto& set : data->sets) {
            set.sites[0].value = set.weights[0] = Real(7);
            for (auto* x : {&set.overlap, &set.kinetic, &set.gaussian}) {
                for (Real& value : x->values)
                    value = Real(7);
                x->records[0].scale = Work(7);
            }
        }
        if (data->interaction.has_value())
            for (auto& x : data->interaction->pairs)
                for (Real& value : x.values)
                    value = Real(7);
        for (Real& weight : data->sum.terms.weights)
            weight = Real(7);
        same.push_back(result(rebuilt) == before);
        data.reset();
        same.push_back(result(rebuilt) == before);
        same.push_back(result(the_factors()) == before);
        std::cout << "kept " << same.size();
        for (const bool x : same)
            std::cout << ' ' << x;
        std::cout << std::endl;
    }
    static std::string result(const Factors& factors) {
        std::ostringstream text;
        std::streambuf* old = std::cout.rdbuf(text.rdbuf());
        results(factors);
        std::cout.rdbuf(old);
        return text.str();
    }

    gausslet::Line<Work> line_;
    std::unique_ptr<const system::Molecule<Real>> molecule_;
    std::unique_ptr<const ProductPlan<Real, Work>> plan_;
    std::unique_ptr<const Factors> factors_;
    std::string refusal_;
    Index number_ = 0;
};

// Data only. After `data` follow all members; the answer is that of `results`, or a refusal
// with the largest single allocation that was made on the way to it.
template <RealScalar Real, RealScalar Work> void read() {
    for (std::string name; std::cin >> name;) {
        if (name != "data")
            throw std::runtime_error("Unknown probe command " + name);
        Reader a;
        HamiltonianData<Real, Work> data;
        members(a, data);
        try {
            begin_largest_allocation();
            const ProductFactors<Real, Work> factors = rebuild_factors(data);
            results(factors);
        } catch (const Error& e) {
            const std::optional<Index> largest = largest_allocation();
            std::cout << "error 0 " << to_string(e.kind()) << ' '
                      << (largest ? std::to_string(*largest) : "uncounted") << ' ' << e.what()
                      << std::endl;
        }
    }
}

template <RealScalar Real, RealScalar Work> void run(std::string_view mode) {
    if (mode == "make")
        Maker<Real, Work>(gausslet::probe::read_line<Work>()).run();
    else
        read<Real, Work>();
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 3)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    const std::string_view mode = argv[2];
    if (mode != "make" && mode != "read")
        return 2;
    establish_numerical_context({bits >= 256 ? bits : 256});
#if defined(MAHOQC_ENABLE_MPFR)
    if (bits >= 256)
        run<MultiPrecision, MultiPrecision>(mode);
    else
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        if (bits == 113)
        run<Binary128, Binary128>(mode);
    else
#endif
        if (bits == 24)
        run<Binary32, Binary64>(mode); // records in binary64
    else if (bits == 53)
        run<Binary64, Binary64>(mode);
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}

#include "gausslet_data.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"
#include "probe.hpp"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <string_view>

// Probe of the line data and of the export (docs/verification/gausslet-executable.md, "Tests"). The
// expected values belong to tools/symbolic/read_gausslet.py and to test_gausslet_data.py beside
// this file.
//
//   line    reads a line as text and compares it with the data that are built in
//   moves   the sites of maps up to 2^30 bohr from the origin, as they are and moved by ten radii
//   foreign reads a line as text and writes an export with it, without an interaction
//   make    solves small systems, writes the export with and without dense matrices, reads it and
//           compares every member and the results of the operators
//   read    a path of a document in each line of the input: "ok", or the error
//   energy  the same, and the energy of the orbitals beside the export with the rebuilt factors

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::gausslet_product;
namespace g = mahoqc::gausslet;

// The numbers of members. The structured bindings below do not compile with another number, so no
// member is forgotten when a type changes.
template <class T> inline constexpr int members_of = 0;
template <class R> inline constexpr int members_of<g::Stored<R>> = 2;
template <> inline constexpr int members_of<g::WidthRatio> = 2;
template <> inline constexpr int members_of<g::Domain> = 2;
template <class R> inline constexpr int members_of<g::Sequence<R>> = 2;
template <class R> inline constexpr int members_of<g::Amplitudes<R>> = 5;
template <class R> inline constexpr int members_of<g::FineOverlaps<R>> = 4;
template <class R> inline constexpr int members_of<g::GramRow<R>> = 6;
template <class R> inline constexpr int members_of<g::Budgets<R>> = 4;
template <class R> inline constexpr int members_of<g::Line<R>> = 7;
template <class R> inline constexpr int members_of<g::MapSpec<R>> = 5;
template <class R> inline constexpr int members_of<g::Quadrature<R>> = 14;
template <class R> inline constexpr int members_of<g::PairRecord<R>> = 15;
template <class R, class W> inline constexpr int members_of<g::OneBody<R, W>> = 4;
template <class R, class W> inline constexpr int members_of<g::PairFactors<R, W>> = 4;
template <class R> inline constexpr int members_of<g::SumRequest<R>> = 3;
template <class R> inline constexpr int members_of<g::GaussianSum<R>> = 10;
template <> inline constexpr int members_of<system::ElectronCounts> = 3;
template <> inline constexpr int members_of<SiteLabels> = 2;
template <class R> inline constexpr int members_of<SystemData<R>> = 5;
template <class R> inline constexpr int members_of<LineData<R>> = 2;
template <class R> inline constexpr int members_of<AxisData<R>> = 5;
template <class R, class W> inline constexpr int members_of<AxisFactors<R, W>> = 6;
template <class R> inline constexpr int members_of<SumData<R>> = 2;
template <> inline constexpr int members_of<OneBodyData> = 2;
template <class R, class W> inline constexpr int members_of<InteractionData<R, W>> = 2;
template <> inline constexpr int members_of<Conventions> = 8;
template <class R> inline constexpr int members_of<OneBodyErrors<R>> = 3;
template <class R> inline constexpr int members_of<SumErrors<R>> = 5;
template <class R> inline constexpr int members_of<InteractionNorms<R>> = 3;
template <class R> inline constexpr int members_of<ErrorData<R>> = 3;
template <class R> inline constexpr int members_of<DenseData<R>> = 2;
template <class R, class W> inline constexpr int members_of<HamiltonianData<R, W>> = 13;

template <int N, class T, class Use> bool with_members(const T& x, const Use& use) {
    if constexpr (N == 2) {
        const auto& [a, b] = x;
        return use(a, b);
    } else if constexpr (N == 3) {
        const auto& [a, b, c] = x;
        return use(a, b, c);
    } else if constexpr (N == 4) {
        const auto& [a, b, c, d] = x;
        return use(a, b, c, d);
    } else if constexpr (N == 5) {
        const auto& [a, b, c, d, e] = x;
        return use(a, b, c, d, e);
    } else if constexpr (N == 6) {
        const auto& [a, b, c, d, e, f] = x;
        return use(a, b, c, d, e, f);
    } else if constexpr (N == 7) {
        const auto& [a, b, c, d, e, f, h] = x;
        return use(a, b, c, d, e, f, h);
    } else if constexpr (N == 8) {
        const auto& [a, b, c, d, e, f, h, i] = x;
        return use(a, b, c, d, e, f, h, i);
    } else if constexpr (N == 10) {
        const auto& [a, b, c, d, e, f, h, i, j, k] = x;
        return use(a, b, c, d, e, f, h, i, j, k);
    } else if constexpr (N == 13) {
        const auto& [a, b, c, d, e, f, h, i, j, k, l, m, n] = x;
        return use(a, b, c, d, e, f, h, i, j, k, l, m, n);
    } else if constexpr (N == 14) {
        const auto& [a, b, c, d, e, f, h, i, j, k, l, m, n, o] = x;
        return use(a, b, c, d, e, f, h, i, j, k, l, m, n, o);
    } else {
        static_assert(N == 15);
        const auto& [a, b, c, d, e, f, h, i, j, k, l, m, n, o, p] = x;
        return use(a, b, c, d, e, f, h, i, j, k, l, m, n, o, p);
    }
}

// Equal in every bit, the sign of a zero included.
struct Same {
    template <class T> static bool of(const T& a, const T& b) {
        if constexpr (members_of<T> > 0) {
            return with_members<members_of<T>>(a, [&](const auto&... x) {
                return with_members<members_of<T>>(
                    b, [&](const auto&... y) { return (of(x, y) && ...); });
            });
        } else if constexpr (RealScalar<T>) {
            return a == b && (a != 0 || (T(1) / a > 0) == (T(1) / b > 0));
        } else {
            return a == b; // integers, flags, text, status
        }
    }
    template <class T> static bool of(const std::optional<T>& a, const std::optional<T>& b) {
        return a.has_value() == b.has_value() && (!a.has_value() || of(*a, *b));
    }
    template <class T> static bool of(const std::vector<T>& a, const std::vector<T>& b) {
        bool result = a.size() == b.size();
        for (std::size_t k = 0; result && k < a.size(); ++k)
            result = of(T(a[k]), T(b[k]));
        return result;
    }
    template <class T, std::size_t N>
    static bool of(const std::array<T, N>& a, const std::array<T, N>& b) {
        bool result = true;
        for (std::size_t k = 0; result && k < N; ++k)
            result = of(a[k], b[k]);
        return result;
    }
};

void expect(bool good, const std::string& what) {
    if (!good)
        throw std::runtime_error("Not equal: " + what);
}

// The meaning of every name, in a list of its own: writer and reader share one list of members, so
// two exchanged names there would come back unchanged.
template <RealScalar Real, RealScalar Work> class Names {
  public:
    using Data = HamiltonianData<Real, Work>;

    Names(const io::JsonValue& document, const Data& data, const std::filesystem::path& directory)
        : root_(document), directory_(directory) {
        const auto& line = data.line.line;
        list("system.charges", data.system.charges);
        for (std::size_t a = 0; a < data.system.positions.size(); ++a)
            for (std::size_t i = 0; i < 3; ++i)
                expect(Same::of(Real(data.system.positions[a][i]),
                                parse_decimal<Real>(
                                    text(at("system.positions.values").elements().at(3 * a + i)))),
                       "positions");
        value("system.charge", data.system.charge);
        value("system.electrons.total", data.system.electrons.total);
        value("system.electrons.alpha", data.system.electrons.alpha);
        value("system.electrons.beta", data.system.electrons.beta);
        value("system.nuclear_repulsion.value", data.system.repulsion);
        value("line.spacing", line.spacing.value);
        value("line.spacing_error", line.spacing.error);
        value("line.stages", Index(line.expansion.stages));
        value("line.first", line.expansion.taps.first);
        list("line.amplitudes", line.expansion.taps.values);
        list("line.storage", line.expansion.storage);
        value("line.preparation", line.expansion.preparation);
        list("line.weighted", line.weighted);
        list("line.fine.values", line.fine.values);
        list("line.fine.radii", line.fine.radii);
        value("line.fine.tail", line.fine.tail);
        list("line.metric.values", line.metric.values);
        list("line.metric.radii", line.metric.radii);
        value("line.metric.arithmetic", line.metric.arithmetic);
        value("line.metric.omitted", line.metric.omitted);
        value("line.metric.transfer", line.metric.transfer);
        value("line.metric.defect", line.metric.defect);
        value("line.domain.sites", line.domain.sites);
        value("line.domain.extent", line.domain.extent);
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& axis = data.axes[i];
            const std::string at = "axes[" + std::to_string(i) + "].";
            list(at + "map.centers.values", axis.map.centers);
            list(at + "map.cores.values", axis.map.cores);
            value(at + "map.strength.value", *axis.map.strength);
            value(at + "map.spacing.value", axis.map.spacing);
            value(at + "map.offset", axis.map.offset);
            value(at + "sites.first", axis.sites.first);
            value(at + "sites.last", axis.sites.last);
            list(at + "projections.values", axis.projections);
            value(at + "set", axis.set);
        }
        for (std::size_t k = 0; k < data.sets.size(); ++k) {
            const auto& set = data.sets[k];
            const std::string at = "sets[" + std::to_string(k) + "].";
            std::vector<Real> positions, radii;
            for (const auto& site : set.sites) {
                positions.push_back(site.value);
                radii.push_back(site.error);
            }
            list(at + "positions.values", positions);
            list(at + "radii.values", radii);
            list(at + "weights.values", set.weights);
            for (const auto& [name, member] : numbers) { // two have the unit of the weights
                const std::string_view field = name;
                const bool unit = field == "largest" || field == "scale";
                value(at + "weight_record." + name + (unit ? ".value" : ""),
                      set.weight_record.*member);
            }
            for (const auto& [name, member] : counts)
                value(at + "weight_record." + name, set.weight_record.*member);
            file(at + "overlap", set.overlap.values);
            file(at + "kinetic", set.kinetic.values);
            file(at + "gaussian", set.gaussian.values);
            std::vector<g::Quadrature<Work>> records = set.overlap.records;
            for (const auto* more : {&set.kinetic.records, &set.gaussian.records})
                records.insert(records.end(), more->begin(), more->end());
            quadratures(at + "records.", records);
        }
        const auto& sum = data.sum.terms;
        value("sum.request.tolerance", data.sum.request->tolerance);
        value("sum.request.range.value", data.sum.request->range);
        value("sum.request.last_node.value", data.sum.request->last_node);
        list("sum.exponents.values", sum.exponents);
        list("sum.weights.values", sum.weights);
        value("sum.step", sum.step);
        value("sum.first", sum.first);
        value("sum.last", sum.last);
        value("sum.node.value", sum.node);
        value("sum.alias", sum.alias);
        value("sum.merged", sum.merged);
        value("sum.rounding", sum.rounding);
        value("sum.evaluation", sum.evaluation);
        value("one_body.charged_axis", data.one_body.charged_axis);
        const auto& errors = data.errors;
        value("errors.one_body.kinetic.value", errors.one_body.kinetic);
        value("errors.one_body.metric", errors.one_body.metric);
        value("errors.one_body.attraction.value", errors.one_body.attraction);
        value("errors.sum.alias", errors.sum->alias);
        value("errors.sum.merged", errors.sum->merged);
        value("errors.sum.contact.value", errors.sum->contact);
        value("errors.sum.lowest.value", errors.sum->lowest);
        value("errors.sum.rounding", errors.sum->rounding);
        if (data.interaction.has_value())
            interaction(data);
    }

  private:
    using Quadrature = g::Quadrature<Work>;
    using Pair = g::PairRecord<Work>;
    static constexpr std::pair<const char*, Work Quadrature::*> numbers[]{
        {"step", &Quadrature::step},
        {"largest", &Quadrature::largest},
        {"scale", &Quadrature::scale},
        {"alternation", &Quadrature::alternation},
        {"refinement", &Quadrature::refinement},
        {"omitted", &Quadrature::omitted},
        {"enlargement", &Quadrature::enlargement},
        {"amplitude", &Quadrature::amplitude},
        {"position", &Quadrature::position},
        {"rounding", &Quadrature::rounding}};
    static constexpr std::pair<const char*, Index Quadrature::*> counts[]{
        {"nodes", &Quadrature::nodes},
        {"halo", &Quadrature::halo},
        {"window", &Quadrature::window}};
    static constexpr std::pair<const char*, Work Pair::*> pair_numbers[]{
        {"sharp_step", &Pair::sharp_step},
        {"inner_alternation", &Pair::inner_alternation},
        {"outer_alternation", &Pair::outer_alternation},
        {"inner_refinement", &Pair::inner_refinement},
        {"outer_refinement", &Pair::outer_refinement},
        {"comparison", &Pair::comparison},
        {"asymmetry", &Pair::asymmetry},
        {"before", &Pair::before}};
    static constexpr std::pair<const char*, Index Pair::*> pair_counts[]{
        {"uniform", &Pair::uniform},       {"local", &Pair::local}, {"compared", &Pair::compared},
        {"unresolved", &Pair::unresolved}, {"row", &Pair::row},     {"column", &Pair::column}};

    void interaction(const Data& data) {
        const auto& pairs = data.interaction->pairs;
        for (std::size_t k = 0; k < pairs.size(); ++k) {
            const std::string at = "interaction.operator.pairs[" + std::to_string(k) + "].";
            file(at + "factors", pairs[k].values);
            std::vector<Quadrature> sums;
            for (const Pair& r : pairs[k].records)
                sums.push_back(r.sum);
            quadratures(at + "records.", sums);
            for (const auto& [name, member] : pair_numbers)
                column(at + "records.", name, pairs[k].records, member);
            for (const auto& [name, member] : pair_counts)
                counted(at + "records." + name, pairs[k].records, member);
        }
        const InteractionNorms<Work>& norms = *data.errors.interaction;
        const char* const axes[]{"x", "y", "z"};
        std::vector<Work> p, error;
        for (std::size_t i = 0; i < 3; ++i)
            value(std::string("errors.interaction.weights.") + axes[i], norms.weights[i]);
        for (std::size_t q = 0; q < norms.p.size(); ++q)
            for (std::size_t i = 0; i < 3; ++i) {
                p.push_back(norms.p[q][i]);
                error.push_back(norms.error[q][i]);
            }
        list("errors.interaction.norms.values", p);
        list("errors.interaction.norm_errors.values", error);
        if (data.dense.one_body.has_value())
            file("dense.one_body.values", *data.dense.one_body);
        if (data.dense.interaction.has_value())
            file("dense.interaction.values", *data.dense.interaction);
    }

    // The value at a path like "sets[0].records.nodes".
    const io::JsonValue& at(const std::string& path) const {
        const io::JsonValue* now = &root_;
        std::size_t i = 0;
        while (now != nullptr && i < path.size()) {
            if (path[i] == '[') {
                const std::size_t end = path.find(']', i);
                now = &now->elements().at(std::stoul(path.substr(i + 1, end - i - 1)));
                i = end + 1;
            } else {
                i += path[i] == '.' ? 1 : 0;
                const std::size_t end = std::min(path.find_first_of(".[", i), path.size());
                now = now->find(path.substr(i, end - i));
                i = end;
            }
        }
        expect(now != nullptr, "member " + path);
        return *now;
    }
    static const std::string& text(const io::JsonValue& x) {
        return x.kind() == io::JsonKind::string ? x.string_value() : x.number_text();
    }
    static bool is(const io::JsonValue& x, const Index& y) { return std::stol(text(x)) == y; }
    template <RealScalar R> static bool is(const io::JsonValue& x, const R& y) {
        return Same::of(parse_decimal<R>(text(x)), y);
    }
    template <class T> void value(const std::string& path, const T& x) const {
        expect(is(at(path), x), "name " + path);
    }
    template <class T> void list(const std::string& path, const std::vector<T>& x) const {
        const auto& elements = at(path).elements();
        bool good = elements.size() == x.size();
        for (std::size_t k = 0; good && k < x.size(); ++k)
            good = is(elements[k], x[k]);
        expect(good, "name " + path);
    }
    template <RealScalar R> void file(const std::string& path, const std::vector<R>& x) const {
        const io::JsonValue& value = at(path);
        const io::ArrayData<R> data =
            io::read_array<R>(value, path, directory_, value.find("unit")->string_value());
        expect(Same::of(data.values, x), "name " + path);
    }
    // One field of all records, in the column that `fields` names.
    template <class Record, class Member>
    void column(const std::string& path, const std::string& name,
                const std::vector<Record>& records, Member member) const {
        const std::vector<io::JsonValue>& fields = at(path + "fields").elements();
        const io::ArrayData<Work> numbers_of =
            io::read_array<Work>(at(path + "numbers"), path, directory_, "mixed");
        const std::size_t place = static_cast<std::size_t>(
            std::find_if(fields.begin(), fields.end(),
                         [&](const io::JsonValue& x) { return x.string_value() == name; }) -
            fields.begin());
        for (std::size_t k = 0; k < records.size(); ++k)
            expect(Same::of(numbers_of.values.at(place + fields.size() * k), records[k].*member),
                   "field " + path + name);
    }
    template <class Record, class Member>
    void counted(const std::string& path, const std::vector<Record>& records, Member member) const {
        std::vector<Index> column;
        for (const Record& r : records)
            column.push_back(r.*member);
        list(path, column);
    }
    void quadratures(const std::string& path, const std::vector<Quadrature>& records) const {
        for (const auto& [name, member] : numbers)
            column(path, name, records, member);
        for (const auto& [name, member] : counts)
            counted(path + name, records, member);
        for (std::size_t k = 0; k < records.size(); ++k)
            expect(at(path + "halved").elements().at(k).boolean_value() == records[k].halved,
                   "field halved");
    }

    const io::JsonValue& root_;
    const std::filesystem::path& directory_;
};

// Element and place of each nucleus, starting functions, sites of each axis or the margin 4, sum.
struct Case {
    std::string name;
    std::vector<std::pair<int, const char*>> nuclei; // on the z axis
    std::vector<std::pair<Index, const char*>> start;
    std::optional<std::array<SiteLabels, 3>> sites;
    std::array<const char*, 3> sum;
    Index charge = 0;
};
const std::array<const char*, 3> fine_sum{"1e-3", "40", "200"}, short_sum{"0.5", "12", "100"};
const std::vector<Case> cases{
    {"S1", {{2, "0"}}, {{0, "2"}, {0, "1"}}, {}, fine_sum},
    {"S2", {{1, "0"}, {1, "1.4"}}, {{0, "1.2"}, {1, "1.2"}, {0, "0.8"}, {1, "0.8"}}, {}, fine_sum},
    {"S3", {{2, "0"}}, {{0, "2"}, {0, "1"}}, {{{{-2, 2}, {-2, 2}, {-2, 2}}}}, short_sum},
    {"S4", {{4, "0"}}, {{0, "3.7"}, {0, "2"}, {0, "1"}, {0, "0.6"}}, {}, fine_sum},
    // Two sets of arrays of the same size, for the faults.
    {"S5",
     {{1, "0"}, {1, "1.4"}},
     {{0, "1.2"}, {1, "1.2"}},
     {{{{-2, 2}, {-2, 2}, {-1, 3}}}},
     short_sum},
    // Two orbitals on few sites, for the independent reader.
    {"S6",
     {{4, "0"}},
     {{0, "3.7"}, {0, "2"}, {0, "1"}, {0, "0.6"}},
     {{{{-2, 2}, {-2, 2}, {-2, 2}}}},
     short_sum},
    // Li+, so that the electrons do not balance the nuclei.
    {"S7", {{3, "0"}}, {{0, "3"}, {0, "1.5"}}, {{{{-2, 2}, {-2, 2}, {-2, 2}}}}, short_sum, 1}};

// The energy of the orbitals that stand beside an export, with the factors made from it.
template <RealScalar Real, RealScalar Work>
Real energy_again(const io::JsonValue& document, const ProductFactors<Real, Work>& factors,
                  const std::filesystem::path& directory) {
    const io::ArrayData<Real> orbitals = io::read_array<Real>(
        io::require_member(document, "orbitals", ""), "orbitals", directory, "dimensionless");
    linalg::Matrix<Real> c(orbitals.shape.at(0), orbitals.shape.at(1));
    for (Index a = 0; a < c.columns(); ++a)
        for (Index i = 0; i < c.rows(); ++i)
            c(i, a) = orbitals.values[static_cast<std::size_t>(i + c.rows() * a)];
    return gausslet_scf::closed_shell_fock(factors, std::as_const(c).view()).energy.total();
}

template <RealScalar Real, RealScalar Work> class Maker {
  public:
    Maker(std::filesystem::path directory, GaussletLine<Work> line)
        : directory_(std::move(directory)), line_(std::move(line)) {}

    void run(const Case& which) {
        const auto dec = [](const char* text) -> Real { return parse_decimal<Real>(text); };
        io::SystemInput<Real> input;
        for (const auto& [z, place] : which.nuclei) {
            io::Atom<Real> atom;
            atom.element = std::string(system::element_symbol(z));
            atom.position = {Real(0), Real(0), dec(place)};
            input.geometry.atoms.push_back(std::move(atom));
        }
        input.charge = which.charge;
        input.multiplicity = 1;
        const auto molecule = system::make_molecule(input);
        constexpr bool narrow = scalar_traits<Real>::name == "binary32";
        ProductRequest<Real> request{dec("0.6"),         Real(1), Real(10), Real(4), {},
                                     {narrow ? 12 : 20}, {}};
        request.sum = {dec(which.sum[0]), dec(which.sum[1]), dec(which.sum[2])};
        if (which.sites.has_value()) {
            request.box = *which.sites;
            request.accuracy.more_sites = 6;
        }
        request.alignment.fill(OnSites::both);
        const auto plan = gausslet_product::plan<Work>(molecule, request);
        const auto factors = add_interaction(prepare_one_body(plan, line_.line));
        lap(which.name + " factors");

        // e^(3/8), the default of the program.
        const Real threshold =
            math::exp(Real(math::log(scalar_traits<Real>::epsilon()) * Real(3) / Real(8)));
        std::vector<gausslet_scf::StartFunction<Real>> start;
        for (const auto& [atom, exponent] : which.start)
            start.push_back({atom, dec(exponent)});
        const gausslet_scf::ClosedShellRequest<Real> solve{
            std::move(start), threshold, Real(Real(1) / 8), 24, 40, true, Index(1) << 30};
        const auto solved = gausslet_scf::solve_closed_shell(factors, molecule, solve);
        if (solved.outcome != gausslet_scf::Outcome::converged)
            throw std::runtime_error("No solution of " + which.name);
        lap(which.name + " solution");

        std::vector<std::string> bank = line_.bank;
        const ExportRequest<Real> plain{bank, "", {}},
            dense{bank, "", plan.sizes().functions <= 125 ? plan.sizes().dense_bytes : Index(0)};
        check(which.name, export_hamiltonian(molecule, factors, plain), factors, *solved.solution);
        if (*dense.dense_limit > 0)
            check(which.name + "-dense", export_hamiltonian(molecule, factors, dense), factors,
                  *solved.solution);
        lap(which.name + " files");
    }

    // Two functions for each axis without an interaction: not prepared and refused; written for the
    // test program with another line; or with the nucleus so far from the origin that the numbers
    // of binary32 are farther apart there than the sites, so that the radius of a site is not
    // small.
    void one_body(std::string_view kind) {
        const Real place(kind == "far" ? 2097152 : 0);
        io::SystemInput<Real> input;
        input.geometry.atoms.push_back({"He", {place, place, place}});
        input.multiplicity = 1;
        const auto molecule = system::make_molecule(input);
        // Far away the second site of binary32 is rounded away from the nucleus, by a fifth of
        // its distance.
        ProductRequest<Real> request{Real(Real(5) / 4), Real(1), Real(10), {}, {}, {10, 4}, {}};
        request.box = std::array<SiteLabels, 3>{{{0, 1}, {0, 1}, {0, 1}}};
        request.sum = {parse_decimal<Real>("0.5"), Real(12), Real(100)};
        request.alignment.fill(OnSites::both);
        const auto factors =
            prepare_one_body(gausslet_product::plan<Work>(molecule, request), line_.line);
        const auto write_one = [&](const std::string& name, const std::string& refusal) {
            const auto data = export_hamiltonian(molecule, factors, {line_.bank, refusal, {}});
            const auto document = write(name, data, nullptr);
            if (kind != "foreign")
                check_document(name, document, data);
        };
        write_one(std::string(kind), "");
        if (kind == "one-body")
            write_one("refused", "The weights were refused: \"\\ \xCE\xB3");
        lap(std::string(kind));
    }

  private:
    using Data = HamiltonianData<Real, Work>;
    using Factors = ProductFactors<Real, Work>;

    void lap(const std::string& what) {
        const auto now = std::chrono::steady_clock::now();
        std::cout << what << ' '
                  << std::chrono::duration_cast<std::chrono::milliseconds>(now - last_).count()
                  << " ms\n";
        last_ = now;
    }
    Data read(const io::JsonValue& document) const {
        return read_hamiltonian<Real, Work>(*document.find("hamiltonian"), "hamiltonian",
                                            directory_);
    }

    Data check_document(const std::string& name, const io::JsonValue& document,
                        const Data& data) const {
        static_cast<void>(Names<Real, Work>(*document.find("hamiltonian"), data, directory_));
        const Data again = read(document);
        expect(Same::of(data, again), name + ": data that were read");
        return again;
    }

    // The document as text goes through the parser, as for a user.
    template <class Solution>
    io::JsonValue write(const std::string& name, const Data& data, const Solution* solution) {
        io::OutputOptions output;
        output.directory = directory_;
        output.prefix = name;
        HamiltonianDocument made = write_hamiltonian(data, output);
        io::JsonValue document = io::JsonValue::object();
        document.add("hamiltonian", std::move(made.value));
        if constexpr (!std::is_same_v<Solution, std::nullptr_t>)
            describe(document, *solution, data, output, made.files);
        for (io::StagedSideCar& file : made.files)
            file.publish();
        const std::string text = io::write_json(document);
        std::ofstream(directory_ / (name + ".json"), std::ios::binary) << text;
        return io::parse_json(text);
    }
    io::JsonValue write(const std::string& name, const Data& data, std::nullptr_t) {
        return write<std::nullptr_t>(name, data, nullptr);
    }

    // Orbitals, energy and one action of each operator, as the original factors give them.
    template <class Solution>
    void describe(io::JsonValue& document, const Solution& solution, const Data&,
                  const io::OutputOptions& output, std::vector<io::StagedSideCar>& files) {
        files.push_back(stage_orbitals(solution.orbitals, output));
        document.add("orbitals", files.back().description());
        io::JsonValue& energy = document.add("energy", io::JsonValue::object());
        const auto& e = solution.energy;
        energy.add("total", io::real_value(e.total()));
        energy.add("nuclear_repulsion", io::real_value(e.nuclear));
        energy.add("one_electron", io::real_value(e.one_electron));
        energy.add("kinetic", io::real_value(e.kinetic));
        energy.add("coulomb", io::real_value(e.coulomb));
        energy.add("exchange", io::real_value(e.exchange));
        document.add("residual", io::real_value(solution.residual));
        document.add("rounding", solution.rounding.energy
                                     ? io::real_value(*solution.rounding.energy)
                                     : io::JsonValue());
        const auto matrix = [&](const char* key, const linalg::Matrix<Real>& x) {
            const std::array<Index, 2> shape{x.rows(), x.columns()};
            const std::span<const Real> values(x.view().data(),
                                               static_cast<std::size_t>(x.rows() * x.columns()));
            document.add(key, io::inline_array<Real>(values, shape, "hartree"));
        };
        matrix("fock", solution.epsilon);
        matrix("one_body_action", one_body_);
        matrix("interaction_action", interaction_);
    }

    template <class Solution> void act(const Factors& factors, const Solution& solution) {
        const auto& c = solution.orbitals;
        one_body_ = linalg::Matrix<Real>(c.rows(), c.columns());
        interaction_ = linalg::Matrix<Real>(c.rows(), c.columns());
        Workspace<Real> workspace(factors.plan());
        linalg::Vector<Real> charges(c.rows());
        for (Index a = 0; a < c.columns(); ++a) {
            OneBody<Real, Work>(factors).apply(c.column(a), one_body_.column(a), workspace);
            for (Index i = 0; i < c.rows(); ++i)
                charges(i) = c(i, a) * c(i, a);
            Interaction<Real, Work>(factors).apply(std::as_const(charges).view(),
                                                   interaction_.column(a), workspace);
        }
    }
    static std::vector<Real> values(const linalg::Matrix<Real>& x) {
        const Real* first = x.view().data();
        return std::vector<Real>(first, first + x.rows() * x.columns());
    }

    template <class Solution>
    void check(const std::string& name, const Data& data, const Factors& factors,
               const Solution& solution) {
        act(factors, solution);
        const std::vector<Real> h = values(one_body_), v = values(interaction_);
        const io::JsonValue document = write(name, data, &solution);
        const Data again = check_document(name, document, data);
        const Factors rebuilt = rebuild_factors(again);
        act(rebuilt, solution);
        expect(Same::of(h, values(one_body_)), name + ": action of h");
        expect(Same::of(v, values(interaction_)), name + ": action of the interaction");
        // The orbitals of the file with the rebuilt factors give the energy again.
        expect(Same::of(energy_again(document, rebuilt, directory_), solution.energy.total()),
               name + ": energy");
    }

    std::filesystem::path directory_;
    GaussletLine<Work> line_;
    linalg::Matrix<Real> one_body_{0, 0}, interaction_{0, 0};
    std::chrono::steady_clock::time_point last_ = std::chrono::steady_clock::now();
};

// Test (b) of the reader on maps alone. Every site must be accepted, and refused after a move by
// ten radii, or to the next number if that is farther.
template <RealScalar Real, RealScalar Work> void moves() {
    Index accepted = 0, refused = 0, same = 0;
    for (const int bits : {-1, 0, 10, 21, 24, 30})
        for (const char* gamma : {"0.28", "0.6", "1.25"})
            for (const int charge : {1, 4})
                for (const bool two : {false, true}) {
                    const Real strength = parse_decimal<Real>(gamma), core(strength / Real(charge));
                    Real place(bits < 0 ? 0 : 1);
                    for (int k = 0; k < bits; ++k)
                        place *= 2;
                    std::vector<Real> centers{place}, cores{core};
                    if (two) {
                        if (Real(place + Real(3)) == place)
                            continue; // one center for binary32
                        centers.push_back(Real(place + Real(3)));
                        cores.push_back(strength);
                    }
                    const g::CoordinateMap<Real, Work> map(
                        g::align<Work>(centers, cores, strength, Real(10)).map);
                    for (Index label = -6; label <= 24; ++label) {
                        const auto x = map.position(math::from_integer<Work>(label));
                        const std::string what = "site " + std::to_string(label) + " at 2^" +
                                                 std::to_string(bits) + ", " + gamma + ", " +
                                                 std::to_string(charge);
                        expect(app::detail::site_in_place(map, label, {x.value, x.radius}),
                               "accepted " + what);
                        ++accepted;
                        for (const int way : {-10, 10}) {
                            Real moved = x.value + Real(way) * x.radius;
                            if (moved == x.value) {
                                ++same;
                                moved = math::adjacent(x.value, way > 0);
                            }
                            expect(!app::detail::site_in_place(map, label, {moved, x.radius}),
                                   "refused " + what);
                            ++refused;
                        }
                    }
                }
    std::cout << accepted << " accepted, " << refused << " refused, " << same
              << " to the next number\n";
}

template <RealScalar Real, RealScalar Work> int run(std::string_view mode, int argc, char** argv) {
    if (mode == "line") {
        const g::Line<Work> text = g::probe::read_line<Work>();
        const GaussletLine<Work> stored = gausslet_line<Work>("w652-1");
        expect(Same::of(text, stored.line), "line of the text and of the data");
        std::cout << stored.file << ' ' << stored.sha256 << '\n';
        for (const char* name : {"w652", "w652-2", ""})
            try {
                static_cast<void>(gausslet_line<Work>(name));
                expect(false, "a line without data");
            } catch (const Error& e) {
                expect(e.kind() == ErrorKind::invalid_input && e.location() == "gausslet.line",
                       "error of an unknown line");
            }
    } else if (mode == "moves") {
        moves<Real, Work>();
    } else if (mode == "make" && argc > 4) {
        Maker<Real, Work> maker(argv[3], gausslet_line<Work>("w652-1"));
        for (int k = 4; k < argc; ++k) {
            const std::string_view name = argv[k];
            if (name == "one-body" || name == "far") {
                maker.one_body(name);
                continue;
            }
            const auto found = std::find_if(cases.begin(), cases.end(),
                                            [&](const Case& x) { return x.name == name; });
            if (found == cases.end())
                return 2;
            maker.run(*found);
        }
    } else if (mode == "foreign" && argc == 4) {
        GaussletLine<Work> line = gausslet_line<Work>("w652-1");
        line.line = g::probe::read_line<Work>();
        Maker<Real, Work>(argv[3], std::move(line)).one_body("foreign");
    } else if (mode == "read" || mode == "energy") {
        for (std::string path; std::getline(std::cin, path);) {
            try {
                const std::filesystem::path file(path);
                const io::JsonValue document = io::read_json_file(file);
                const auto data =
                    read_hamiltonian<Real, Work>(io::require_member(document, "hamiltonian", ""),
                                                 "hamiltonian", file.parent_path());
                std::string answer = "ok"; // printed when nothing can fail any more
                if (mode == "energy")
                    answer += ' ' + format_decimal(energy_again<Real, Work>(
                                        document, rebuild_factors(data), file.parent_path()));
                std::cout << answer << std::endl;
            } catch (const Error& e) {
                std::cout << to_string(e.kind()) << " | " << e.location() << " | " << e.what()
                          << std::endl;
            }
        }
    } else {
        return 2;
    }
    return 0;
}
} // namespace

int main(int argc, char** argv) try {
    if (argc < 3)
        return 2;
    const int bits = std::stoi(argv[1]);
    const std::string_view mode = argv[2];
    establish_numerical_context({bits >= 256 ? bits : 256});
    if (mode == "precision") { // of a process without line data
#if defined(MAHOQC_ENABLE_MPFR)
        try {
            static_cast<void>(gausslet_line<MultiPrecision>("w652-1"));
        } catch (const Error& e) {
            std::cout << to_string(e.kind()) << " | " << e.location() << " | " << e.what() << '\n';
        }
#endif
        return 0;
    }
#if defined(MAHOQC_ENABLE_MPFR)
    if (bits >= 256)
        return run<MultiPrecision, MultiPrecision>(mode, argc, argv);
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
    if (bits == 113)
        return run<Binary128, Binary128>(mode, argc, argv);
#endif
    if (bits == 24)
        return run<Binary32, Binary64>(mode, argc, argv);
    return bits == 53 ? run<Binary64, Binary64>(mode, argc, argv) : 2;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
